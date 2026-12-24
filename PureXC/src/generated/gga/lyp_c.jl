# Written by gen/convert.jl from math/gga/lyp_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lyp_c}) = Val(:lyp_c)
_math_density(::Val{:lyp_c}) = 1.0e-14
_math_external(::Val{:lyp_c}) = ()
_math_defaults(::Val{:lyp_c}, ::Type{Float64}) = (; a = 0.04918, b = 0.132, c = 0.2533, d = 0.349)
_math_defaults(::Val{:lyp_c}, ::Type{Float32}) = (; a = 0.04918f0, b = 0.132f0, c = 0.2533f0, d = 0.349f0)
_math_defaults(::Val{:lyp_c}, ::Type{BigFloat}) = (; a = big"0.04918", b = big"0.132", c = big"0.2533", d = big"0.349")
_math_file(::Val{:tm_lyp_c}) = Val(:lyp_c)
_math_density(::Val{:tm_lyp_c}) = 1.0e-14
_math_external(::Val{:tm_lyp_c}) = ()
_math_defaults(::Val{:tm_lyp_c}, ::Type{Float64}) = (; a = 0.0393, b = 0.21, c = 0.41, d = 0.15)
_math_defaults(::Val{:tm_lyp_c}, ::Type{Float32}) = (; a = 0.0393f0, b = 0.21f0, c = 0.41f0, d = 0.15f0)
_math_defaults(::Val{:tm_lyp_c}, ::Type{BigFloat}) = (; a = big"0.0393", b = big"0.21", c = big"0.41", d = big"0.15")
_math_constants(::Val{:lyp_c}, ::Type{Float64}) = (; _c1 = 36.462398978764774, _r1_18 = 0.05555555555555555, _r5_2 = 2.5, _r1_9 = 0.1111111111111111, _r4_3 = 1.3333333333333333, _c2 = 11.484936000752768, _r1_2 = 0.5, _r1_36 = 0.027777777777777776, _rm11_24 = -0.4583333333333333, _r1_4 = 0.25)
_math_constants(::Val{:lyp_c}, ::Type{Float32}) = (; _c1 = 36.4624f0, _r1_18 = 0.055555556f0, _r5_2 = 2.5f0, _r1_9 = 0.11111111f0, _r4_3 = 1.3333334f0, _c2 = 11.484936f0, _r1_2 = 0.5f0, _r1_36 = 0.027777778f0, _rm11_24 = -0.45833334f0, _r1_4 = 0.25f0)
_math_constants(::Val{:lyp_c}, ::Type{BigFloat}) = (; _c1 = big"3.646239897876477709830531007679444286812385105520059275780826298995346002384477e+01", _r1_18 = big"5.555555555555555555555555555555555555555555555555555555555555555555555555555544e-02", _r5_2 = big"2.5e+00", _r1_9 = big"1.111111111111111111111111111111111111111111111111111111111111111111111111111109e-01", _r4_3 = big"1.333333333333333333333333333333333333333333333333333333333333333333333333333339e+00", _c2 = big"1.148493600075276726376998663781487868892648954002366283123383012600368493281721e+01", _r1_2 = big"5e-01", _r1_36 = big"2.777777777777777777777777777777777777777777777777777777777777777777777777777772e-02", _rm11_24 = big"-4.583333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _r1_4 = big"2.5e-01")

@inline function _math_construct(::Val{:lyp_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a, b, c) = _q
    _q1 = -c
    _q3 = a * b
    _q2 = 4 * a
    return MathGGA{:lyp_c, _T, _P}((; _q..., _q1, _q3, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:lyp_c}, _p::MathPoint, _a, _b)
    _R = _math_type(_p.n)
    (; _c1, _r1_18, _r1_9, _r4_3, _r5_2) = _math_constants(Val(:lyp_c), _R)
    (; _q1, _q2, _q3, c, d) = _f.params
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    _v1 = n_a * n_b
    _v4 = _math_through(
        @inline(
            function (_u2)
                local r = fast_invcbrt(_u2)
                local _v3 = 1 + d * r
                local damping = fast_div(_math_exp(_q1 * r), _v3) * _math_rpow(_u2, Val(-11), Val(3))
                local delta = c * r + d * fast_div(r, _v3)
                return (_u2 * _v3, damping, delta, _u2^2)
            end
        ), n
    )
    _v5 = _v4[1]
    damping = _v4[2]
    delta = _v4[3]
    _v6 = _v4[4]
    _local_part_ = fast_div(_v1, _v5)
    _kinetic_ = _math_rpow(n_a, Val(8), Val(3)) + _math_rpow(n_b, Val(8), Val(3))
    kinetic = _c1 * _kinetic_
    _v7 = _r1_18 * ((47 - 7 * delta) * sigma) - (_r5_2 - _r1_18 * delta) * (sigma_a + sigma_b)
    gradient = _v7 - _r1_9 * fast_div((-11 + delta) * (n_a * sigma_a + n_b * sigma_b), n)
    rest = -_r4_3 * (_v6 * sigma_ab) - n_a^2 * sigma_b - n_b^2 * sigma_a
    return -_q2 * _local_part_ - _q3 * (damping * (_v1 * (kinetic + gradient) + rest))
end

@inline function _math_total(_f::MathGGA{:lyp_c}, _p::_MathRestricted, _a, _b)
    _R = _math_type(_p.n)
    (; _c2, _r1_18, _r1_2, _r1_36, _r1_4, _r5_2, _rm11_24) = _math_constants(Val(:lyp_c), _R)
    (; _q1, _q3, a, c, d) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local r = fast_invcbrt(_u1)
                local _v3 = 1 + d * r
                local local_part = fast_div(_v2, _u1 * _v3)
                local damping = fast_div(_math_exp(_q1 * r), _v3) * _math_rpow(_u1, Val(-11), Val(3))
                local _kinetic_ = _math_rpow(_u1, Val(8), Val(3))
                local delta = c * r + d * fast_div(r, _v3)
                return (local_part, damping, _v2, _kinetic_, delta)
            end
        ), n
    )
    local_part = _v4[1]
    damping = _v4[2]
    _v5 = _v4[3]
    _kinetic_ = _v4[4]
    delta = _v4[5]
    kinetic = _c2 * _kinetic_
    gradient = _r1_18 * ((47 - 7 * delta) * sigma) - _r1_2 * ((_r5_2 - _r1_18 * delta) * sigma) - _r1_36 * fast_div((-11 + delta) * (n * sigma), n)
    _rest_ = _v5 * sigma
    rest = _rm11_24 * _rest_
    return -a * local_part - _q3 * (damping * (_r1_4 * (_v5 * (kinetic + gradient)) + rest))
end

_math_shape(::MathGGA{:lyp_c}) = _JointTotal()
kind(::MathGGA{:lyp_c}) = :correlation
