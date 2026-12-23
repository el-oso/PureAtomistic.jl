# Written by gen/convert.jl from math/gga/opwlyp_d_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:opwlyp_d_xc}) = Val(:opwlyp_d_xc)
_math_external(::Val{:opwlyp_d_xc}) = ()
_math_defaults(::Val{:opwlyp_d_xc}, ::Type{Float64}) = (; bx = 0.00402, cexp = 0.8894, dpow = 0.79, eps = 1.0e-6)
_math_defaults(::Val{:opwlyp_d_xc}, ::Type{Float32}) = (; bx = 0.00402f0, cexp = 0.8894f0, dpow = 0.79f0, eps = 1.0f-6)
_math_defaults(::Val{:opwlyp_d_xc}, ::Type{BigFloat}) = (; bx = big"0.00402", cexp = big"0.8894", dpow = big"0.79", eps = big"1e-6")
_math_constants(::Val{:opwlyp_d_xc}, ::Type{Float64}) = (; cx = 0.9305257363491001, _c2 = -0.9305257363491001, b0 = 0.0018903811666999262, _c4 = 0.0496, _c5 = 0.144, _c6 = 0.2262, _c7 = 0.346)
_math_constants(::Val{:opwlyp_d_xc}, ::Type{Float32}) = (; cx = 0.9305257f0, _c2 = -0.9305257f0, b0 = 0.0018903812f0, _c4 = 0.0496f0, _c5 = 0.144f0, _c6 = 0.2262f0, _c7 = 0.346f0)
_math_constants(::Val{:opwlyp_d_xc}, ::Type{BigFloat}) = (; cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", b0 = big"1.890381166699926213072127067451501784318011991192567502741574230037974224726592e-03", _c4 = big"0.04960", _c5 = big"0.144", _c6 = big"0.2262", _c7 = big"0.346")

@inline function _math_construct(::Val{:opwlyp_d_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, _c5, _c6, _c7, b0) = _math_constants(Val(:opwlyp_d_xc), _R)
    (; bx, cexp) = _q
    _q1 = bx - b0
    _q2 = -cexp
    _q3 = 6 * bx
    return MathGGA{:opwlyp_d_xc, _T, _P}((; _q..., _q1, _q2, _q3), (; corr = _math_build(Val(:lyp_c), _P, _P, (; a = _c4, b = _c5, c = _c6, d = _c7))), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:opwlyp_d_xc}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c2, cx) = _math_constants(Val(:opwlyp_d_xc), _R)
    (; _q1, _q2, _q3, bx, dpow, eps) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_pow(fast_sqrt(_u1), dpow)
                local num_s = bx * _u1 - _q1 * (_u1 * _math_exp(_q2 * _u1)) - eps * _v2
                local den_s = cx * (1 + _q3 * (_u1 * _b88_h(_u1))) + eps * _v2
                return fast_div(num_s, den_s)
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(n_s, Val(4), Val(3)) * (1 + _v3)))
end

@inline function _math_total(_f::MathGGA{:opwlyp_d_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.corr, _p)
end

@inline function _math_total(_f::MathGGA{:opwlyp_d_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.corr, _p)
end

_math_shape(::MathGGA{:opwlyp_d_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:opwlyp_d_xc}) = :exchange_correlation
