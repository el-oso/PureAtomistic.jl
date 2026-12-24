# Written by gen/convert.jl from math/gga/lm_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lm_c}) = Val(:lm_c)
_math_density(::Val{:lm_c}) = 1.0e-12
_math_external(::Val{:lm_c}) = ()
_math_defaults(::Val{:lm_c}, ::Type{Float64}) = (; f = 0.15)
_math_defaults(::Val{:lm_c}, ::Type{Float32}) = (; f = 0.15f0)
_math_defaults(::Val{:lm_c}, ::Type{BigFloat}) = (; f = big"0.15")
_math_constants(::Val{:lm_c}, ::Type{Float64}) = (; _c1 = 2.8284271247461903, J = 0.00214355792182506, _c3 = 0.6173226313209664, _c4 = 0.7777777777777778, _c5 = -1.745415106125124)
_math_constants(::Val{:lm_c}, ::Type{Float32}) = (; _c1 = 2.828427f0, J = 0.0021435579f0, _c3 = 0.6173226f0, _c4 = 0.7777778f0, _c5 = -1.7454151f0)
_math_constants(::Val{:lm_c}, ::Type{BigFloat}) = (; _c1 = big"2.828427124746190097603377448419396157139343750753896146353359475981464956924204e+00", J = big"2.143557921825059651871774065310922744076958800306164319383060630257969168149463e-03", _c3 = big"6.173226313209664624034410819392309901522474052943872815921111295986953077427496e-01", _c4 = big"7.777777777777777777777777777777777777777777777777777777777777777777777777777739e-01", _c5 = big"-1.745415106125123978875000636778282490365157589267688325356547697850944710706172e+00")

@inline function _math_construct(::Val{:lm_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c5) = _math_constants(Val(:lm_c), _R)
    (; f) = _q
    _q1 = _c5 * f
    return MathGGA{:lm_c, _T, _P}((; _q..., _q1), (; vbh_c = _math_build(Val(:vbh_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:lm_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; J, _c1, _c3) = _math_constants(Val(:lm_c), _R)
    (; _q1) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _F_ = fast_sqrt(sigma * _math_rpow(n, Val(-8), Val(3))) * _math_rpow(n, Val(1), Val(6))
    _d_ = _math_through(
        @inline(
            function (_u1)
                local _u1_upf = _u1.upf
                local _u1_umf = _u1.umf
                local _d_ = fast_sqrt(_math_rpow(_u1_upf, Val(5), Val(3)) + _math_rpow(_u1_umf, Val(5), Val(3)))
                return _d_
            end
        ), _z
    )
    _whole_ = fast_div(_math_exp(_q1 * _F_) * sigma, _d_ * _math_rpow(n, Val(4), Val(3)))
    whole = _c1 * _whole_
    _channels_ = sigma_a * _math_rpow(n_a, Val(-4), Val(3)) + sigma_b * _math_rpow(n_b, Val(-4), Val(3))
    return n * _component_per_particle(_c.vbh_c, _p) + J * (whole - _c3 * _channels_)
end

@inline function _math_total(_f::MathGGA{:lm_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; J, _c4) = _math_constants(Val(:lm_c), _R)
    (; _q1) = _f.params
    n = _p.n
    sigma = _p.sigma
    _F_ = fast_sqrt(sigma * _math_rpow(n, Val(-8), Val(3))) * _math_rpow(n, Val(1), Val(6))
    _v1 = _math_rpow(n, Val(-4), Val(3))
    _whole_ = (_math_exp(_q1 * _F_) * sigma) * _v1
    whole = 2 * _whole_
    _channels_ = sigma * _v1
    return n * _component_per_particle(_c.vbh_c, _p) + J * (whole - _c4 * _channels_)
end

_math_shape(::MathGGA{:lm_c}) = _JointTotal()
kind(::MathGGA{:lm_c}) = :correlation
