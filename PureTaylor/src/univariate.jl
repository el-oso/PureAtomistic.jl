import Base: sqrt, cbrt, exp, expm1, log, log1p, atan

# s·(a - value(a)): the part of `a` without constant term, scaled by `s`.
function _scaled_nilpotent(a::Taylor{N, K, M, T, L}, s::T) where {N, K, M, T, L}
    return Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? zero(T) : s * a.c[i], Val(L)))
end

# The constant `x` in the type of `a`.
_constant_like(a::Taylor{N, K, M, T, L}, x::T) where {N, K, M, T, L} = Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? x : zero(T), Val(L)))

# The unrolled body of `compose`: the K Horner steps, each with its own degree limit.
# With `inline`, the body carries the inline hint (see `_INLINE_MAX`).
function _compose_unrolled_body(K, inline = false)
    body = quote
        $(inline ? Expr(:meta, :inline) : nothing)
        t = _scaled_nilpotent(a, s)
        p = _constant_like(a, d[$(K + 1)])
    end
    for j in (K - 1):-1:0
        push!(body.args, :(p = mul_truncated(t, p, Val(true), Val($(K - j))) + d[$(j + 1)]))
    end
    push!(body.args, :p)
    return body
end

"""
    compose(a::Taylor{N,K,M,T}, d::NTuple{K+1,T}, s::T)

The series of a univariate function `f` of `a`: `Σₖ d[k+1]·(s·(a - value(a)))ᵏ` for `k = 0..K`.
`d` holds the normalized derivatives of `f` at `x = value(a)` in the variable `t = s·(a - x)`,
`d[k+1] = fᵏ(x)/(k!·sᵏ)`; with `s = 1` they are the normalized derivatives `fᵏ(x)/k!`. `d` and `s`
must have the coefficient type `T` of `a`, and `d` must have `K + 1` entries; otherwise it throws an
`ArgumentError`.
"""
# Horner's rule; the partial sum multiplied by tʲ in the end is needed only to degree K - j, so each
# step is a degree-limited product. Unrolled up to `_UNROLL_MAX` coefficients, `_compose_loop` above.
@generated function compose(a::Taylor{N, K, M, T, L}, d::NTuple{K1, T}, s::T) where {N, K, M, T, L, K1}
    K1 == K + 1 || return :(throw(ArgumentError($("PureTaylor: compose needs K + 1 = $(K + 1) derivatives, got $K1"))))
    _use_loop(L) && return :(_compose_loop(a, d, s))
    return _compose_unrolled_body(K, L <= _INLINE_MAX)
end

# The unrolled form at any size, for `K1 == K + 1`; the tests compare it with the loop form.
@generated _compose_unrolled(a::Taylor{N, K, M, T, L}, d::NTuple{K1, T}, s::T) where {N, K, M, T, L, K1} =
    _compose_unrolled_body(K, L <= _INLINE_MAX)

# `compose` by its Horner steps, for `K1 == K + 1`, with the same arithmetic as the unrolled form.
# Step D (D = 1, …, K) forms the partial sum p_D = t·p_{D-1} + d[K - D + 1] to degree D, from
# p_0 = d[K + 1]. A coefficient of degree e of p_D reads only coefficients of degree below e of
# p_{D-1}, and it is zero for D < e; so the steps run together, degree by degree: for each group of
# `_chain_plan` (degree e), the chains of all steps D = e, …, K pass over the pairs once, reading
# each coefficient of t once for all of them. The scratch array holds versions e to K of each
# coefficient of degree e (`_version_rows`); version K is the result.
@noinline function _compose_loop(a::Taylor{N, K, M, T, L}, d::NTuple{K1, T}, s::T) where {N, K, M, T, L, K1}
    c = _with_scratch(T, Val(_version_size(Val(N), Val(K), Val(M))), _scaled_nilpotent(a, s), d, ()) do sc, t, d, _
        _compose_chains!(sc, t, d)
        # The tables are read inside the closure, not captured by it: a capture is a copy.
        return _loop_tuple(T, Val(L)) do j
            _load(sc, Int(_version_rows(Val(N), Val(K), Val(M))[j]) + K - Int(_degrees(Val(N), Val(K), Val(M))[j]) + 1)
        end
    end
    return Taylor{N, K, M, T, L}(c)
end

function _compose_chains!(sc, t::Taylor{N, K, M, T}, d::NTuple{K1, T}) where {N, K, M, T, K1}
    plan = _chain_plan(Val(N), Val(K), Val(M), Val(M), Val(true))
    rows = _version_rows(Val(N), Val(K), Val(M))
    W = _lanes(plan)
    # Zero blocks of t past its constant term (whose segment is not in the chains); where there are
    # any, the degrees of the partial sums with a non-finite coefficient are tracked in `nonfinite`.
    zt = _block_bits(iszero, t.c, Val(N), Val(K), Val(M), T) & ~UInt64(1)
    track = _skippable(T) && !iszero(zt)
    nonfinite = UInt64(0)
    # The constant term: p_0 = d[K + 1], and each step adds d[K - D + 1] to the zero constant term
    # of the product (the constant term of t is left out).
    for D in 0:K
        x = iszero(D) ? d[K + 1] : zero(T) + d[K - D + 1]
        track && (nonfinite |= UInt64(!isfinite(x)))
        _store!(sc, D + 1, x)
    end
    q, r = 1, 1
    for g in eachindex(plan.deg)
        e = Int(plan.deg[g])
        q0, q1 = q + W * Int(plan.seg[r + 1]), q + W * Int(plan.seg[r + e + 1])
        if iszero(e)
            q, r = q1, r + 2
            continue
        end
        started = q1 > q0
        skip = track ? _skip_mask((zt, UInt64(0)), (UInt64(0), ~nonfinite), e) : UInt64(0)
        # Versions v0 to v0 + C - 1 of each output in one pass, C ≤ 4; a pass of one version reads as
        # many entries as it multiplies, so 5 versions run as 3 and 2 rather than 4 and 1.
        v0 = 1
        while v0 <= K - e + 1
            n = K - e + 2 - v0
            if n == 4 || n >= 6
                nonfinite = _compose_pass(Val(4), sc, t, plan, rows, nonfinite, track, skip, q, q0, q1, r, g, e, v0, started)
                v0 += 4
            elseif n >= 3
                nonfinite = _compose_pass(Val(3), sc, t, plan, rows, nonfinite, track, skip, q, q0, q1, r, g, e, v0, started)
                v0 += 3
            elseif n == 2
                nonfinite = _compose_pass(Val(2), sc, t, plan, rows, nonfinite, track, skip, q, q0, q1, r, g, e, v0, started)
                v0 += 2
            else
                nonfinite = _compose_pass(Val(1), sc, t, plan, rows, nonfinite, track, skip, q, q0, q1, r, g, e, v0, started)
                v0 += 1
            end
        end
        q = q1
        r += e + 2
    end
    return nothing
end

# Versions v0 to v0 + C - 1 (steps D = e + v - 1) of the outputs of group g of degree e ≥ 1, whose
# pairs start at `q` and, past those of t's constant term, are `q0:q1 - 1`; returns the bits of the
# degrees with a non-finite coefficient so far (when `track`). Version v of an output reads version
# D - 1 of the partial sums, at position k′ + D - 1 (`_chain_plan` with `rows`). The segments of the
# bits of `skip` (products of a zero block of t with a finite block of the partial sums) are left
# out, as in `_mul_into!`.
@inline function _compose_pass(::Val{C}, sc, t::Taylor{N, K, M, T}, plan, rows, nonfinite::UInt64, track::Bool, skip::UInt64, q::Int, q0::Int, q1::Int, r::Int, g::Int, e::Int, v0::Int, started::Bool) where {C, N, K, M, T}
    W = _lanes(plan)
    acc = ntuple(_ -> ntuple(_ -> -zero(T), Val(C)), Val(W))
    off = e + v0 - 3
    acc = iszero(skip) ? _lane_steps(acc, t.c, sc, plan.pairs, q0, q1, off) :
        _segment_steps(acc, t.c, sc, plan.pairs, off, plan.seg, r, q, 1, e, skip)
    for l in 1:W
        j = Int(plan.out[W * (g - 1) + l])
        for v in 1:C
            x = started ? acc[l][v] : zero(T)
            track && (nonfinite |= UInt64(!isfinite(x)) << e)
            _store!(sc, Int(rows[j]) + v0 + v - 1, x)
        end
    end
    return nonfinite
end

# log(a) above `_UNROLL_MAX` coefficients (log1p: a replaced by 1 + a), from b·L' = a' with b = a,
# b_0 = y (log1p: b = 1 + a, b_0 = y = 1 + value(a)). Applied with Euler's operator, with
# u_α = |α|·L_α, it gives, for |α| = k ≥ 1, u_α = (k·a_α - Σ_{β ≠ 0} a_β·u_{α-β}) / y, the sum by
# the pairs of `_chain_plan` without its segment of a's constant term, in its order, and u_0 = 0;
# then L_α = u_α / k. The result's value is v. Products of a zero block of a with a finite block of u are
# left out, as in `_mul_into!`.
@noinline function _log_loop(a::Taylor{N, K, M, T, L}, v::T, y::T) where {N, K, M, T, L}
    c = _with_scratch(T, Val(2 * L), a.c, (v, y), ()) do s, x, (v, y), _
        _log_chains!(s, x, y, Val(N), Val(K), Val(M), T)
        _store!(s, L + 1, v)
        return _scratch_tuple(s, T, L, Val(L))
    end
    return Taylor{N, K, M, T, L}(c)
end

# u in the scratch entries 1:L, L in the entries L + 1:2L.
function _log_chains!(s, x, y::T, ::Val{N}, ::Val{K}, ::Val{M}, ::Type{T}) where {N, K, M, T}
    plan = _chain_plan(Val(N), Val(K), Val(M), Val(M))
    L = _nstored(Val(K), Val(M))
    U, R = _Shifted(s, 0), _Shifted(s, L)
    _store!(U, 1, zero(T))
    za = _block_bits(iszero, x, Val(N), Val(K), Val(M), T) & ~UInt64(1)
    track = _skippable(T) && !iszero(za)
    nonfinite = UInt64(0)
    W = _lanes(plan)
    q, r = 1, 1
    for g in eachindex(plan.deg)
        k = Int(plan.deg[g])
        q0, q1 = q + W * Int(plan.seg[r + 1]), q + W * Int(plan.seg[r + k + 1])
        if k > 0
            skip = track ? _skip_mask((za, UInt64(0)), (UInt64(0), ~nonfinite), k) : UInt64(0)
            acc = ntuple(_ -> -zero(T), Val(W))
            acc = iszero(skip) ? _lane_steps(acc, x, U, plan.pairs, q0, q1, 0) :
                _segment_steps(acc, x, U, plan.pairs, 0, plan.seg, r, q, 1, k, skip)
            for l in 1:W
                j = Int(plan.out[W * (g - 1) + l])
                u = (T(k) * x[j] - acc[l]) / y
                track && (nonfinite |= UInt64(!isfinite(u)) << k)
                _store!(U, j, u)
                _store!(R, j, u / T(k))
            end
        end
        q = q1
        r += k + 2
    end
    return nothing
end

# Reached when the series coefficients `d` or the scale `s` are not of the coefficient type of `a`,
# as for a Taylor with integer coefficients.
compose(a::Taylor{N, K, M, T}, d::Tuple, s) where {N, K, M, T} = throw(
    ArgumentError(lazy"PureTaylor: the series of a Taylor with coefficient type $T needs coefficients of type $(eltype(d)); seed the variables with floating-point or Rational values")
)

# The unrolled body of `_recurrence`.
function _recurrence_unrolled_body(K)
    b = [Symbol(:b, k) for k in 0:K]
    body = Expr(:block, Expr(:meta, :inline), :($(b[1]) = b0))
    for k in 1:K
        push!(body.args, :($(b[k + 1]) = g($(b[k]), $k)))
    end
    push!(body.args, Expr(:tuple, b...))
    return body
end

# (b₀, g(b₀, 1), g(g(b₀, 1), 2), …): the K + 1 terms of the recurrence bₖ = g(bₖ₋₁, k), unrolled up
# to `_UNROLL_MAX` terms and by `_loop_recurrence` above.
@generated function _recurrence(g, b0, ::Val{K}) where {K}
    _use_loop(K + 1) && return :(_loop_recurrence(g, b0, Val($(K + 1))))
    return _recurrence_unrolled_body(K)
end

# The unrolled form at any size; the tests compare it with the loop form.
@generated _recurrence_unrolled(g, b0, ::Val{K}) where {K} = _recurrence_unrolled_body(K)

# (x + h)ᵖ = xᵖ·(1 + h/x)ᵖ = Σₖ xᵖ·binomial(p, k)·(h/x)ᵏ, with the generalized binomial
# coefficient of real p built by its recurrence binomial(p, k) = binomial(p, k-1)·(p - k + 1)/k.
# Inlined, like `*` (arith.jl).
@inline function _power_series(a::Taylor{N, K, M, T}, v, p) where {N, K, M, T}
    d = _recurrence((b, k) -> b * (p - T(k - 1)) / T(k), v, Val(K))
    return compose(a, d, inv(value(a)))
end

"""
    power_series(a::Taylor, p, v)

The series of `aᵖ` for a real `p`, converted to the coefficient type of `a`, whose value is `v`, given
by the caller as `value(a)^p` (for example `x * fast_cbrt(x)` for `p = 4/3`). The coefficients are
`v·binomial(p, k)·(h/x)ᵏ` with `x = value(a)` and `h = a - x`, formed in one series, so no factor
series has to be representable: in a product such as `a * fast_cbrt(a)` a coefficient of the factor
can overflow where the product's fits. Domain: positive `value(a)`, unchecked.

`v` is not checked against `value(a)^p`: every coefficient is proportional to `v`, so the result is
`(v / value(a)^p)·aᵖ`. `p` is converted to the coefficient type, so a `Float64` exponent with a
`Rational` coefficient type is its binary fraction (4/3 becomes 6004799503160661//4503599627370496).
"""
# Inlined, like `*` (arith.jl).
@inline power_series(a::Taylor{N, K, M, T}, p::Real, v::Real) where {N, K, M, T} =
    _power_series(a, convert(T, v), convert(T, p))

"""
    sqrt(a::Taylor)

The series of `√a`, with its value from Base's `sqrt` (a negative value throws `DomainError`). At value
0 the derivatives are singular: every coefficient but the value is `NaN`.
"""
sqrt(a::Taylor{N, K, M, T}) where {N, K, M, T} = _power_series(a, sqrt(value(a)), inv(T(2)))

"""
    cbrt(a::Taylor)

The series of `∛a`, with its value from Base's `cbrt`. At value 0 the derivatives are singular: every
coefficient but the value is `NaN`.
"""
cbrt(a::Taylor{N, K, M, T}) where {N, K, M, T} = _power_series(a, cbrt(value(a)), inv(T(3)))

# Base defines `^(::Number, ::Rational)`; a `Rational` method of its own keeps the `Real` one
# unambiguous. An integer-valued exponent of magnitude at most 2^62 takes the integer-power path
# (products only), which stays finite at value 0.
function _real_power(a::Taylor{N, K, M, T}, p::Real) where {N, K, M, T}
    q = convert(T, p)
    isinteger(q) && abs(q) <= T(2)^62 && return a^trunc(Int, q)
    return _power_series(a, value(a)^q, q)
end

"""
    a^p

The series of `aᵖ` for a real (or rational) `p`, converted to the coefficient type of `a`. An
integer-valued `p` is the integer power. Otherwise the value comes from Base's `^` (a negative value
throws `DomainError`), and at value 0 the derivatives are singular: every coefficient but the value is
`NaN`.
"""
^(a::Taylor, p::Real) = _real_power(a, p)
^(a::Taylor, p::Rational) = _real_power(a, p)

# exp(x + h) = Σₖ e/k!·hᵏ with e = exp(x); the series of expm1 differs only in its value `v`.
@inline function _exp_taylor(a::Taylor{N, K, M, T}, v, e) where {N, K, M, T}
    d = _recurrence((b, k) -> b / T(k), e, Val(K))
    return compose(a, ntuple(i -> i == 1 ? v : d[i], Val(K + 1)), one(T))
end

"""
    exp(a::Taylor)

The series of `exp(a)`, with its value from Base's `exp`.
"""
exp(a::Taylor) = (e = exp(value(a)); _exp_taylor(a, e, e))

"""
    expm1(a::Taylor)

The series of `exp(a) - 1`, with its value from Base's `expm1`.
"""
expm1(a::Taylor) = _exp_taylor(a, expm1(value(a)), exp(value(a)))

# log(y + h) = log(y) + Σₖ₌₁ (-1)ᵏ⁻¹/k·(h/y)ᵏ, at y = x for log and y = 1 + x for log1p. Above
# `_UNROLL_MAX` coefficients, by the recurrence of `_log_loop`.
@inline function _log_series(a::Taylor{N, K, M, T, L}, v, y) where {N, K, M, T, L}
    _use_loop(L) && v isa T && y isa T && return _log_loop(a, v, y)
    d = ntuple(i -> i == 1 ? v : (iseven(i) ? one(T) : -one(T)) / T(i - 1), Val(K + 1))
    return compose(a, d, inv(y))
end

"""
    log(a::Taylor)

The series of `log(a)`, with its value from Base's `log` (a negative value throws `DomainError`). At
value 0 the value is Base's `-Inf`, without an error, and the higher coefficients are non-finite.
"""
log(a::Taylor) = _log_series(a, log(value(a)), value(a))

"""
    log1p(a::Taylor)

The series of `log(1 + a)`, with its value from Base's `log1p` (a value below -1 throws
`DomainError`). At value -1 the value is Base's `-Inf`, without an error, and the higher
coefficients are non-finite.
"""
log1p(a::Taylor{N, K, M, T}) where {N, K, M, T} = _log_series(a, log1p(value(a)), one(T) + value(a))

# atan(x + h) = atan(x) + Σₖ₌₁ q_{k-1}/k·hᵏ, with q the series of 1/(1 + t²) at t = x:
# q₀ = 1/(1 + x²) and q_j = -(2x·q_{j-1} + q_{j-2})/(1 + x²), q₋₁ = 0. The recurrence runs on the
# pairs (q_{j-1}, q_j); its last pair, q_K, is not used.
@inline function _atan_series(a::Taylor{N, K, M, T}, v) where {N, K, M, T}
    x = value(a)
    r = inv(one(T) + x * x)
    q = _recurrence((b, k) -> (b[2], -(T(2) * x * b[2] + b[1]) * r), (zero(T), r), Val(K))
    d = ntuple(i -> i == 1 ? v : q[i - 1][2] / T(i - 1), Val(K + 1))
    return compose(a, d, one(T))
end

"""
    atan(a::Taylor)

The series of `atan(a)`, with its value from Base's `atan`.
"""
atan(a::Taylor) = _atan_series(a, atan(value(a)))

"""
    a^b
    r^b

The series of `aᵇ` for a `Taylor` exponent `b`, as `exp(b·log(a))`; a real base `r` is converted to
the coefficient type of `b`, and `ℯ^b` is `exp(b)`. The base's value goes through `log`: a negative
value throws `DomainError`, and at value 0 the result has non-finite coefficients.
"""
^(a::Taylor, b::Taylor) = exp(b * log(a))
^(r::Real, b::Taylor{N, K, M, T}) where {N, K, M, T} = exp(b * log(convert(T, r)))
^(::Irrational{:ℯ}, b::Taylor) = exp(b)
