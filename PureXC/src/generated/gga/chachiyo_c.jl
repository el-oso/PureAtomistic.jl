# Written by gen/convert.jl from math/gga/chachiyo_c.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:chachiyo_c}) = Val(:chachiyo_c)
_math_density(::Val{:chachiyo_c}) = 1.0e-14
_math_external(::Val{:chachiyo_c}) = ()
_math_defaults(::Val{:chachiyo_c}, ::Type{Float64}) = (; h = 0.06672632)
_math_defaults(::Val{:chachiyo_c}, ::Type{Float32}) = (; h = 0.06672632f0)
_math_defaults(::Val{:chachiyo_c}, ::Type{BigFloat}) = (; h = big"0.06672632")
_math_constants(::Val{:chachiyo_c}, ::Type{Float64}) = (; _c1 = 0.0634682060977037)
_math_constants(::Val{:chachiyo_c}, ::Type{Float32}) = (; _c1 = 0.0634682f0)
_math_constants(::Val{:chachiyo_c}, ::Type{BigFloat}) = (; _c1 = big"6.346820609770370420246162509321621809282043244840840805430262659272008406501258e-02")

@inline function _math_construct(::Val{:chachiyo_c}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:chachiyo_c, _T, _P}(_q, (; chachiyo_mod_c = _math_build(Val(:chachiyo_mod_c), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_total(_f::MathGGA{:chachiyo_c}, _p::MathPoint, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:chachiyo_c), _R)
    (; h) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _z = _p.z
    _v1 = _component_per_particle(_c.chachiyo_mod_c, _p)
    _v3 = _math_through(
        @inline(
            function (_u2)
                local _u2_upf = _u2.upf
                local _u2_umf = _u2.umf
                local _ph_ = _math_rpow(_u2_upf, Val(2), Val(3)) + _math_rpow(_u2_umf, Val(2), Val(3))
                return _ph_^2
            end
        ), _z
    )
    _v4 = _math_exp(h * (fast_inv(_v1) * fast_log1p(_c1 * (_v3 * fast_div(_sigma * _math_rpow(_n, Val(-7), Val(3)), _v3)))))
    eps = _v1 * _v4
    return _n * eps
end

@inline function _math_total(_f::MathGGA{:chachiyo_c}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _c1) = _math_constants(Val(:chachiyo_c), _R)
    (; h) = _f.params
    _n = _p.n
    _sigma = _p.sigma
    _v1 = _component_per_particle(_c.chachiyo_mod_c, _p)
    eps = _v1 * _math_exp(h * (fast_inv(_v1) * fast_log1p(_c1 * (_sigma * _math_rpow(_n, Val(-7), Val(3))))))
    return _n * eps
end

_math_shape(::MathGGA{:chachiyo_c}) = _ReducedTotal()
kind(::MathGGA{:chachiyo_c}) = :correlation
