# Written by gen/convert.jl from math/gga/cs1_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cs1_c}) = Val(:cs1_c)
_math_external(::Val{:cs1_c}) = ()
_math_defaults(::Val{:cs1_c}, ::Type{Float64}) = (; c1 = -0.018897, c2 = 0.15524, c3 = -0.159068, c4 = 0.007953, d = 0.349, gamma = 0.006)
_math_defaults(::Val{:cs1_c}, ::Type{Float32}) = (; c1 = -0.018897f0, c2 = 0.15524f0, c3 = -0.159068f0, c4 = 0.007953f0, d = 0.349f0, gamma = 0.006f0)
_math_defaults(::Val{:cs1_c}, ::Type{BigFloat}) = (; c1 = big"-0.018897", c2 = big"0.155240", c3 = big"-0.159068", c4 = big"0.007953", d = big"0.349", gamma = big"0.006")
_math_constants(::Val{:cs1_c}, ::Type{Float64}) = (; _c1 = 0.15749013123685915, _r1_2 = 0.5, _r1_4 = 0.25, _c2 = 1.2599210498948732)
_math_constants(::Val{:cs1_c}, ::Type{Float32}) = (; _c1 = 0.15749013f0, _r1_2 = 0.5f0, _r1_4 = 0.25f0, _c2 = 1.2599211f0)
_math_constants(::Val{:cs1_c}, ::Type{BigFloat}) = (; _c1 = big"1.574901312368591455959013259097785438212814330876884975102468890194124595642445e-01", _r1_2 = big"5e-01", _r1_4 = big"2.5e-01", _c2 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00")

@inline function _math_construct(::Val{:cs1_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _r1_4) = _math_constants(Val(:cs1_c), _R)
    (; c2, c4, d, gamma) = _q
    _q1 = c2 * gamma^2
    _q2 = c4 * gamma^2
    _q3 = _c2 * d
    _q4 = _r1_4 * gamma
    _q5 = c2 * _q4^2
    return MathGGA{:cs1_c, _T, _P}((; _q..., _q1, _q2, _q3, _q4, _q5), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:cs1_c}, _p::MathPoint, _a, _b)
    (; _q1, _q2, c1, c3, d, gamma) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _v2 = _math_through(@inline((_u1) -> (fast_div(_u1, 1 + d * fast_invcbrt(_u1)), _math_rpow(_u1, Val(8), Val(3)))), n_a)
    _v3 = _v2[1]
    _v4 = _v2[2]
    _red_a_ = fast_div(sigma_a, _v4 + gamma * sigma_a)
    par_a = _v3 * (c1 + _q1 * _red_a_^2)
    _v6 = _math_through(@inline((_u5) -> (fast_div(_u5, 1 + d * fast_invcbrt(_u5)), _math_rpow(_u5, Val(8), Val(3)))), n_b)
    _v7 = _v6[1]
    _v8 = _v6[2]
    _red_b_ = fast_div(sigma_b, _v8 + gamma * sigma_b)
    par_b = _v7 * (c1 + _q1 * _red_b_^2)
    _v10 = _math_through(@inline((_u9) -> (_u9 * (1 + d * fast_invcbrt(_u9)), _math_rpow(_u9, Val(8), Val(3)))), n)
    _v11 = _v10[1]
    _v12 = _v10[2]
    _red_ = fast_div(sigma, _v12 + gamma * sigma)
    opposite = fast_div(n_a * n_b, _v11) * (c3 + _q2 * _red_^2)
    return par_a + par_b + opposite
end

@inline function _math_total(_f::MathGGA{:cs1_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_2, _r1_4) = _math_constants(Val(:cs1_c), _R)
    (; _q2, _q3, _q4, _q5, c1, c3, d, gamma) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_invcbrt(_u1)
                return (fast_div(_u1, 1 + _q3 * _v2), _math_rpow(_u1, Val(8), Val(3)), fast_div(_u1^2, _u1 * (1 + d * _v2)))
            end
        ), n
    )
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _v3[3]
    _red_a_ = fast_div(sigma, _c1 * _v5 + _q4 * sigma)
    _par_a_ = _v4 * (c1 + _q5 * _red_a_^2)
    par_a = _r1_2 * _par_a_
    _red_ = fast_div(sigma, _v5 + gamma * sigma)
    _opposite_ = _v6 * (c3 + _q2 * _red_^2)
    opposite = _r1_4 * _opposite_
    return par_a + par_a + opposite
end

_math_shape(::MathGGA{:cs1_c}) = _JointTotal()
kind(::MathGGA{:cs1_c}) = :correlation
