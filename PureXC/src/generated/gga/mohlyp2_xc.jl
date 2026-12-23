# Written by gen/convert.jl from math/gga/mohlyp2_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mohlyp2_xc}) = Val(:mohlyp2_xc)
_math_external(::Val{:mohlyp2_xc}) = ()
_math_defaults(::Val{:mohlyp2_xc}, ::Type{Float64}) = (; a1 = 1.05151, a2 = 1.8497564, gx = 0.006, wc = 0.5)
_math_defaults(::Val{:mohlyp2_xc}, ::Type{Float32}) = (; a1 = 1.05151f0, a2 = 1.8497564f0, gx = 0.006f0, wc = 0.5f0)
_math_defaults(::Val{:mohlyp2_xc}, ::Type{BigFloat}) = (; a1 = big"1.05151", a2 = big"1.8497564", gx = big"0.006", wc = big"0.5")
_math_constants(::Val{:mohlyp2_xc}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, cx = 0.9305257363491001)
_math_constants(::Val{:mohlyp2_xc}, ::Type{Float32}) = (; _c1 = -0.9305257f0, cx = 0.9305257f0)
_math_constants(::Val{:mohlyp2_xc}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:mohlyp2_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; cx) = _math_constants(Val(:mohlyp2_xc), _R)
    (; a2, gx) = _q
    _q1 = (a2 / cx) * gx^2
    return MathGGA{:mohlyp2_xc, _T, _P}((; _q..., _q1), (; lyp_c = lyp_c(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:mohlyp2_xc}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:mohlyp2_xc), _R)
    (; _q1, a1, gx) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _v_s_ = fast_div(_u1, 1 + gx * _u1)
                return _v_s_^2
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    Fx_s = a1 + _q1 * _v2
    return (; energy = _c1 * (_math_rpow(n_s, Val(4), Val(3)) * Fx_s))
end

@inline function _math_total(_f::MathGGA{:mohlyp2_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; wc) = _f.params
    n = _p.n
    return wc * (n * _component_per_particle(_c.lyp_c, _p))
end

@inline function _math_total(_f::MathGGA{:mohlyp2_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; wc) = _f.params
    n = _p.n
    return wc * (n * _component_per_particle(_c.lyp_c, _p))
end

_math_shape(::MathGGA{:mohlyp2_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:mohlyp2_xc}) = :exchange_correlation
