# Written by gen/convert.jl from math/gga/htbs_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:htbs_x}) = Val(:htbs_x)
_math_external(::Val{:htbs_x}) = ()
_math_defaults(::Val{:htbs_x}, ::Type{Float64}) = (; s1 = 0.6, s2 = 2.6)
_math_defaults(::Val{:htbs_x}, ::Type{Float32}) = (; s1 = 0.6f0, s2 = 2.6f0)
_math_defaults(::Val{:htbs_x}, ::Type{BigFloat}) = (; s1 = big"0.6", s2 = big"2.6")
_math_constants(::Val{:htbs_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _c2 = 0.016455307846020558, _c3 = -0.9305257363491001)
_math_constants(::Val{:htbs_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _c2 = 0.016455308f0, _c3 = -0.9305257f0)
_math_constants(::Val{:htbs_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:htbs_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; s1, s2) = _q
    _q1 = 1 / (s2 - s1)
    return MathGGA{:htbs_x, _T, _P}((; _q..., _q1), (; rpbe_x = _math_build(Val(:rpbe_x), _P, _P), wc_x = _math_build(Val(:wc_x), _P, _P)), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:htbs_x}, _s::MathChannel)
    _c = _f.components
    _R = _math_type(_s.n)
    (; _c1, _c2, _c3) = _math_constants(Val(:htbs_x), _R)
    (; _q1, s1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local v = _math_min(_math_max(_q1 * (-s1 + _c1 * fast_sqrt(_u1)), 0), 1)
                local g = v^3 * (10 - 15 * v + 6 * v^2)
                local _v2 = _c2 * _u1
                return g * _component_value(_c.rpbe_x, _v2) + (1 - g) * _component_value(_c.wc_x, _v2)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c3 * (_math_rpow(_n_s, Val(4), Val(3)) * _v3))
end

_math_shape(::MathGGA{:htbs_x}) = _ChannelSum()
kind(::MathGGA{:htbs_x}) = :exchange
