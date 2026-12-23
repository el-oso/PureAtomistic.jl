# Written by gen/convert.jl from math/gga/mohlyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mohlyp_xc}) = Val(:mohlyp_xc)
_math_external(::Val{:mohlyp_xc}) = ()
_math_defaults(::Val{:mohlyp_xc}, ::Type{Float64}) = (; a1 = 1.0, a2 = 1.292, cc = 0.5, gamma = 0.006)
_math_defaults(::Val{:mohlyp_xc}, ::Type{Float32}) = (; a1 = 1.0f0, a2 = 1.292f0, cc = 0.5f0, gamma = 0.006f0)
_math_defaults(::Val{:mohlyp_xc}, ::Type{BigFloat}) = (; a1 = big"1.0", a2 = big"1.292", cc = big"0.5", gamma = big"0.006")
_math_constants(::Val{:mohlyp_xc}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, cx = 0.9305257363491001)
_math_constants(::Val{:mohlyp_xc}, ::Type{Float32}) = (; _c1 = -0.9305257f0, cx = 0.9305257f0)
_math_constants(::Val{:mohlyp_xc}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:mohlyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; cx) = _math_constants(Val(:mohlyp_xc), _R)
    (; a2, cc, gamma) = _q
    _q1 = a2 * gamma^2 / cx
    _q2 = 1 - cc
    return MathGGA{:mohlyp_xc, _T, _P}((; _q..., _q1, _q2), (; lda_c_vwn = lda_c_vwn(_P), lyp_c = lyp_c(_P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:mohlyp_xc}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:mohlyp_xc), _R)
    (; _q1, a1, gamma) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local _w_s_ = fast_div(_u1, 1 + gamma * _u1)
                return _w_s_^2
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(n_s, Val(4), Val(3)) * (a1 + _q1 * _v2)))
end

@inline function _math_total(_f::MathGGA{:mohlyp_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q2, cc) = _f.params
    n = _p.n
    return n * (_q2 * _component_per_particle(_c.lda_c_vwn, _p) + cc * _component_per_particle(_c.lyp_c, _p))
end

@inline function _math_total(_f::MathGGA{:mohlyp_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q2, cc) = _f.params
    n = _p.n
    return n * (_q2 * _component_per_particle(_c.lda_c_vwn, _p) + cc * _component_per_particle(_c.lyp_c, _p))
end

_math_shape(::MathGGA{:mohlyp_xc}) = _ChannelsAndTotal()
kind(::MathGGA{:mohlyp_xc}) = :exchange_correlation
