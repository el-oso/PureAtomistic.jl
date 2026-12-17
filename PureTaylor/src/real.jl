import Base: convert, promote_rule, float, <, <=, ==, isless, floor

# A Taylor number as a `Real`: conversion from other reals, promotion, and comparison.

# The coefficients of the target mask from those of `a`: each stored multi-index of mask `M` reads
# its coefficient of `a` (mask `Ma`, which must lie within `M`) or zero, converted to `T`.
@generated function _widen(::Type{Taylor{N, K, M, T, L}}, a::Taylor{N, K, Ma}) where {N, K, M, T, L, Ma}
    iszero(Ma & ~M) || return :(throw(InexactError(:convert, Taylor{N, K, M, T, L}, a)))
    pos = Dict(α => j for (j, α) in enumerate(stored_indices(Val(N), Val(K), Val(Ma))))
    terms = map(stored_indices(Val(N), Val(K), Val(M))) do α
        haskey(pos, α) ? :(convert(T, a.c[$(pos[α])])) : :(zero(T))
    end
    return :(Taylor{N, K, M, T, L}($(Expr(:tuple, terms...))))
end

"""
    convert(::Type{Taylor{N,K,M,T,L}}, x::Real)
    Taylor{N,K,M,T,L}(x::Real)

`x` as a Taylor number of the given type. A non-Taylor `x` is the constant `x` (its value converted
to `T`, every other coefficient zero); a Taylor `x` over the same `N` and `K` keeps its coefficients,
converted to `T`, with zeros for the multi-indices its mask does not store. A Taylor `x` whose mask
holds a variable that `M` does not throws an `InexactError`.
"""
convert(::Type{Taylor{N, K, M, T, L}}, x::Real) where {N, K, M, T, L} =
    Taylor{N, K, M, T, L}(ntuple(i -> i == 1 ? convert(T, x) : zero(T), Val(L)))
convert(::Type{Taylor{N, K, M, T, L}}, a::Taylor{N, K}) where {N, K, M, T, L} = _widen(Taylor{N, K, M, T, L}, a)
convert(::Type{D}, a::D) where {D <: Taylor} = a

Taylor{N, K, M, T, L}(x::Real) where {N, K, M, T, L} = convert(Taylor{N, K, M, T, L}, x)
Taylor{N, K, M, T, L}(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L} = a

# The Taylor type over the union of two masks, with the promoted coefficient type.
@generated function _union_type(::Type{Taylor{N, K, M1, T1, L1}}, ::Type{Taylor{N, K, M2, T2, L2}}) where {N, K, M1, M2, T1, T2, L1, L2}
    M = M1 | M2
    return Taylor{N, K, M, promote_type(T1, T2), binomial(count_ones(M) + K, K)}
end

"""
    promote_rule(::Type{Taylor{N,K,M,T,L}}, ::Type{S<:Real})

A Taylor number and a non-Taylor real promote to the Taylor type with coefficient type
`promote_type(T, S)`. Two Taylor numbers over the same `N` and `K` promote to the union of their
masks, with the promoted coefficient type. Taylor numbers of different `N` or `K` do not promote: their
promotion throws an `ArgumentError` naming both shapes.
"""
promote_rule(::Type{Taylor{N, K, M, T, L}}, ::Type{S}) where {N, K, M, T, L, S <: Real} =
    Taylor{N, K, M, promote_type(T, S), L}
# Base promotes BigFloat with any Real, so without this rule `promote_type(Taylor, BigFloat)` recurses
# between the two argument orders.
promote_rule(::Type{BigFloat}, ::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L} =
    Taylor{N, K, M, promote_type(T, BigFloat), L}
promote_rule(::Type{Taylor{N, K, M1, T1, L1}}, ::Type{Taylor{N, K, M2, T2, L2}}) where {N, K, M1, M2, T1, T2, L1, L2} =
    _union_type(Taylor{N, K, M1, T1, L1}, Taylor{N, K, M2, T2, L2})
promote_rule(::Type{Taylor{N1, K1, M1, T1, L1}}, ::Type{Taylor{N2, K2, M2, T2, L2}}) where {N1, K1, M1, T1, L1, N2, K2, M2, T2, L2} =
    throw(ArgumentError(lazy"PureTaylor: Taylor numbers in N = $N1 variables to order K = $K1 and in N = $N2 variables to order K = $K2 cannot be combined"))

"""
    float(::Type{Taylor{N,K,M,T,L}})
    float(a::Taylor)

The Taylor type with coefficient type `float(T)`, and `a` converted to it.
"""
float(::Type{Taylor{N, K, M, T, L}}) where {N, K, M, T, L} = Taylor{N, K, M, float(T), L}
float(a::Taylor) = convert(float(typeof(a)), a)

"""
    floor(I::Type{<:Integer}, a::Taylor)

The integer part of the value of `a`. `floor` is constant between its jumps, so its derivatives vanish
and are dropped; the result selects a cell of a piecewise function whose pieces carry the derivatives.
"""
floor(::Type{I}, a::Taylor) where {I <: Integer} = floor(I, value(a))

"""
    Float64(a::Taylor), Float32(a::Taylor), Float16(a::Taylor)

The value of a constant Taylor number (every coefficient but the value zero) as a float; any other
Taylor number throws an `InexactError`, as a conversion that would drop its derivatives.
"""
function (::Type{F})(a::Taylor{N, K, M, T, L}) where {F <: Union{Float16, Float32, Float64}, N, K, M, T, L}
    all(i -> iszero(a.c[i]), 2:L) || throw(InexactError(nameof(F), F, a))
    return F(value(a))
end

"""
    a < b, a <= b, a == b, isless(a, b)

Comparisons as for ForwardDiff's dual numbers: the values decide, and when they are equal the
coefficients of order 1 and above, in their stored order, break the tie, compared lexicographically
(a real that is not a Taylor number has every such coefficient zero). Two Taylor numbers are
compared over the union of their masks. So `a == b` holds only when every coefficient is equal, and
`iszero(a)` only when `a` is zero to every order; a branch on `<` takes the branch of the values
unless they are equal.
"""
<(a::Taylor, b::Taylor) = ((x, y) = promote(a, b); _lex(<, ==, x.c, y.c))
<=(a::Taylor, b::Taylor) = ((x, y) = promote(a, b); _lex(<, ==, x.c, y.c) || x.c == y.c)
==(a::Taylor, b::Taylor) = ((x, y) = promote(a, b); x.c == y.c)
isless(a::Taylor, b::Taylor) = ((x, y) = promote(a, b); _lex(isless, isequal, x.c, y.c))

<(a::Taylor, b::Real) = value(a) < b || (value(a) == b && _first_nonzero(a) < 0)
<(a::Real, b::Taylor) = a < value(b) || (a == value(b) && _first_nonzero(b) > 0)
<=(a::Taylor, b::Real) = a < b || a == b
<=(a::Real, b::Taylor) = a < b || a == b
==(a::Taylor, b::Real) = value(a) == b && iszero(_first_nonzero(a))
==(a::Real, b::Taylor) = b == a
# Base defines `==` for a real and an `AbstractIrrational` in either order.
==(a::Taylor, b::AbstractIrrational) = value(a) == b && iszero(_first_nonzero(a))
==(a::AbstractIrrational, b::Taylor) = b == a
isless(a::Taylor, b::Real) = isless(value(a), b) || (isequal(value(a), b) && isless(_first_nonzero(a), 0))
isless(a::Real, b::Taylor) = isless(a, value(b)) || (isequal(a, value(b)) && isless(0, _first_nonzero(b)))
# Base defines `isless` for a real and an `AbstractFloat` in either order.
isless(a::Taylor, b::AbstractFloat) = isless(value(a), b) || (isequal(value(a), b) && isless(_first_nonzero(a), 0))
isless(a::AbstractFloat, b::Taylor) = isless(a, value(b)) || (isequal(a, value(b)) && isless(0, _first_nonzero(b)))

# Whether `x` precedes `y` lexicographically, with `lt` deciding at the first entry where `eq` fails.
function _lex(lt::F, eq::G, x::NTuple{L}, y::NTuple{L}) where {F, G, L}
    for i in 1:L
        eq(x[i], y[i]) || return lt(x[i], y[i])
    end
    return false
end

# The first coefficient of order 1 or above of `a` that is not zero (a NaN counts), or zero.
function _first_nonzero(a::Taylor{N, K, M, T, L}) where {N, K, M, T, L}
    for i in 2:L
        iszero(a.c[i]) || return a.c[i]
    end
    return zero(T)
end
