# Written by gen/convert.jl from math/gga/cs1_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cs1_c}) = Val(:cs1_c)
_math_external(::Val{:cs1_c}) = ()
_math_defaults(::Val{:cs1_c}, ::Type{Float64}) = (; c1 = -0.018897, c2 = 0.15524, c3 = -0.159068, c4 = 0.007953, d = 0.349, gamma = 0.006)
_math_defaults(::Val{:cs1_c}, ::Type{Float32}) = (; c1 = -0.018897f0, c2 = 0.15524f0, c3 = -0.159068f0, c4 = 0.007953f0, d = 0.349f0, gamma = 0.006f0)
_math_defaults(::Val{:cs1_c}, ::Type{BigFloat}) = (; c1 = big"-0.018897", c2 = big"0.155240", c3 = big"-0.159068", c4 = big"0.007953", d = big"0.349", gamma = big"0.006")
_math_constants(::Val{:cs1_c}, ::Type{Float64}) = (; _r1_4 = 0.25)
_math_constants(::Val{:cs1_c}, ::Type{Float32}) = (; _r1_4 = 0.25f0)
_math_constants(::Val{:cs1_c}, ::Type{BigFloat}) = (; _r1_4 = big"2.5e-01")

@inline function _math_construct(::Val{:cs1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c2, c4, gamma) = _q
    _q1 = c2 * gamma^2
    _q2 = c4 * gamma^2
    return MathGGA{:cs1_c, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:cs1_c}, _s::MathChannel)
    (; _q1, c1, d, gamma) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> (fast_div(_math_rpow(_u1, Val(4), Val(3)), d + fast_cbrt(_u1)), _math_rpow(_u1, Val(-8), Val(3)))), n_s)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> fast_div(_u5, 1 + gamma * _u5)^2), sigma_s * _v4)
    same_s = _v3 * (c1 + _q1 * _v6)
    return (; energy = nothing, same = same_s)
end

@inline function _math_total(_f::MathGGA{:cs1_c}, _p::MathPoint, _a, _b)
    (; _q2, c3, d, gamma) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    same_a = _a.same
    same_b = _b.same
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> fast_div(_u1, 1 + gamma * _u1)^2), sigma * _math_rpow(n, Val(-8), Val(3)))
    opposite = fast_div(n_a * n_b, n + d * _math_rpow(n, Val(2), Val(3))) * (c3 + _q2 * _v2)
    return same_a + same_b + opposite
end

@inline function _math_total(_f::MathGGA{:cs1_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _r1_4) = _math_constants(Val(:cs1_c), _R)
    (; _q2, c3, d, gamma) = _f.params
    n = _p.n
    same_a = _a.same
    sigma = _p.sigma
    _v2 = _math_through(@inline((_u1) -> (fast_div(_u1^2, _u1 + d * _math_rpow(_u1, Val(2), Val(3))), _math_rpow(_u1, Val(-8), Val(3)))), n)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _v6 = _math_through(@inline((_u5) -> fast_div(_u5, 1 + gamma * _u5)^2), sigma * _v4)
    _opposite_ = _v3 * (c3 + _q2 * _v6)
    opposite = _r1_4 * _opposite_
    return same_a + same_a + opposite
end

_math_shape(::MathGGA{:cs1_c}) = _ChannelsAndTotal()
kind(::MathGGA{:cs1_c}) = :correlation
