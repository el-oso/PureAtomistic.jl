# Written by gen/convert.jl from math/gga/cap_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cap_x}) = Val(:cap_x)
_math_external(::Val{:cap_x}) = ()
_math_defaults(::Val{:cap_x}, ::Type{Float64}) = (; c = 0.05240533950570443, mu = 0.2195149727645171)
_math_defaults(::Val{:cap_x}, ::Type{Float32}) = (; c = 0.05240534f0, mu = 0.21951497f0)
_math_defaults(::Val{:cap_x}, ::Type{BigFloat}) = (; c = big"0.05240533950570443", mu = big"0.2195149727645171")
_math_constants(::Val{:cap_x}, ::Type{Float64}) = (; _c1 = 0.1282782438530422, _r1_10000 = 0.0001, _c2 = -0.9305257363491001, _r1_2 = 0.5, _r1_3 = 0.3333333333333333, _r1_4 = 0.25, _c3 = 0.016455307846020558)
_math_constants(::Val{:cap_x}, ::Type{Float32}) = (; _c1 = 0.12827824f0, _r1_10000 = 0.0001f0, _c2 = -0.9305257f0, _r1_2 = 0.5f0, _r1_3 = 0.33333334f0, _r1_4 = 0.25f0, _c3 = 0.016455308f0)
_math_constants(::Val{:cap_x}, ::Type{BigFloat}) = (; _c1 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01", _r1_10000 = big"1.000000000000000000000000000000000000000000000000000000000000000000000000000005e-04", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _r1_2 = big"5e-01", _r1_3 = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", _r1_4 = big"2.5e-01", _c3 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:cap_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _r1_2, _r1_3, _r1_4) = _math_constants(Val(:cap_x), _R)
    (; c, mu) = _q
    _q2 = -(_r1_2 + c)
    _q3 = _r1_3 + c + c^2
    _q4 = -(_r1_4 + 11 * c / 12 + 3 * c^2 / 2 + c^3)
    _q1 = _c3 * mu
    return MathGGA{:cap_x, _T, _P}((; _q..., _q2, _q3, _q4, _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:cap_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, _r1_10000) = _math_constants(Val(:cap_x), _R)
    (; _q1, _q2, _q3, _q4, c, mu) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    F = _math_through(
        @inline(
            function (_u1)
                local _v2 = _c1 * fast_sqrt(_u1)
                local _v3 = _math_max_from(Val(2), _v2, _r1_10000)
                local _v4 = fast_log1p(_v3)
                local F = _math_select(_math_lt_from(Val(2), _v2, _r1_10000), 1 + _q1 * (_u1 * _math_poly(_v2, (1, _q2, _q3, _q4))), 1 + mu * fast_div(_v3 * _v4, 1 + c * _v4))
                return F
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(4), Val(3)) * F))
end

_math_shape(::MathGGA{:cap_x}) = _ChannelSum()
kind(::MathGGA{:cap_x}) = :exchange
