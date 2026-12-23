# Written by gen/convert.jl from math/gga/lm_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lm_c}) = Val(:lm_c)
_math_density(::Val{:lm_c}) = 1.0e-12
_math_external(::Val{:lm_c}) = ()
_math_defaults(::Val{:lm_c}, ::Type{Float64}) = (; f = 0.15)
_math_defaults(::Val{:lm_c}, ::Type{Float32}) = (; f = 0.15f0)
_math_defaults(::Val{:lm_c}, ::Type{BigFloat}) = (; f = big"0.15")
_math_constants(::Val{:lm_c}, ::Type{Float64}) = (; J = 0.00214355792182506, _c2 = 2.8284271247461903, _c3 = 0.2449846485906698, _c4 = 1.5874010519681996, _c5 = -1.745415106125124)
_math_constants(::Val{:lm_c}, ::Type{Float32}) = (; J = 0.0021435579f0, _c2 = 2.828427f0, _c3 = 0.24498464f0, _c4 = 1.587401f0, _c5 = -1.7454151f0)
_math_constants(::Val{:lm_c}, ::Type{BigFloat}) = (; J = big"2.143557921825059651871774065310922744076958800306164319383060630257969168149463e-03", _c2 = big"2.828427124746190097603377448419396157139343750753896146353359475981464956924204e+00", _c3 = big"2.449846485906697820380687291929888459442155625808487739048284940301971593221579e-01", _c4 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00", _c5 = big"-1.745415106125123978875000636778282490365157589267688325356547697850944710706172e+00")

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
    (; J, _c2, _c3) = _math_constants(Val(:lm_c), _R)
    (; _q1) = _f.params
    _z = _p.z
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    sigma = _p.sigma
    sigma_a = _p.a.sigma
    sigma_b = _p.b.sigma
    _v1 = sigma * _math_rpow(n, Val(-8), Val(3))
    _F_ = fast_sqrt(_v1) * _math_rpow(n, Val(1), Val(6))
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _d_ = fast_sqrt(_math_rpow(_u2_upf, Val(5), Val(3)) + _math_rpow(_u2_umf, Val(5), Val(3)))
                return (_d_, _math_rpow(_u2_upf, Val(4), Val(3)), _math_rpow(_u2_umf, Val(4), Val(3)))
            end
        ), _z
    )
    _d_ = _v3[1]
    _v4 = _v3[2]
    _v5 = _v3[3]
    _local_part_ = (sigma_a * _math_rpow(n_a, Val(-8), Val(3))) * _v4 + (sigma_b * _math_rpow(n_b, Val(-8), Val(3))) * _v5
    _v6 = J * (fast_cbrt(n) * (_c2 * fast_div(_math_exp(_q1 * _F_) * _v1, _d_) - _c3 * _local_part_))
    return n * (_component_per_particle(_c.vbh_c, _p) + _v6)
end

@inline function _math_total(_f::MathGGA{:lm_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; J, _c3, _c4) = _math_constants(Val(:lm_c), _R)
    (; _q1) = _f.params
    n = _p.n
    sigma = _p.sigma
    _v1 = sigma * _math_rpow(n, Val(-8), Val(3))
    _F_ = fast_sqrt(_v1) * _math_rpow(n, Val(1), Val(6))
    _v2 = _c4 * _v1
    _local_part_ = _v2 + _v2
    _v3 = _component_per_particle(_c.vbh_c, _p) + J * (fast_cbrt(n) * (2 * (_math_exp(_q1 * _F_) * _v1) - _c3 * _local_part_))
    return n * _v3
end

_math_shape(::MathGGA{:lm_c}) = _JointTotal()
kind(::MathGGA{:lm_c}) = :correlation
