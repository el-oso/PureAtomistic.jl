# Written by gen/convert.jl from math/gga/ol2_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ol2_x}) = Val(:ol2_x)
_math_external(::Val{:ol2_x}) = ()
_math_defaults(::Val{:ol2_x}, ::Type{Float64}) = (; a = 0.07064, c = 34.0135)
_math_defaults(::Val{:ol2_x}, ::Type{Float32}) = (; a = 0.07064f0, c = 34.0135f0)
_math_defaults(::Val{:ol2_x}, ::Type{BigFloat}) = (; a = big"0.07064", c = big"34.0135")
_math_constants(::Val{:ol2_x}, ::Type{Float64}) = (; _r1_72 = 0.013888888888888888, _c1 = 1.2599210498948732, _c2 = -0.9305257363491001, cx = 0.9305257363491001)
_math_constants(::Val{:ol2_x}, ::Type{Float32}) = (; _r1_72 = 0.013888889f0, _c1 = 1.2599211f0, _c2 = -0.9305257f0, cx = 0.9305257f0)
_math_constants(::Val{:ol2_x}, ::Type{BigFloat}) = (; _r1_72 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888886e-02", _c1 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00", _c2 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:ol2_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, cx) = _math_constants(Val(:ol2_x), _R)
    (; a, c) = _q
    _q1 = _c1 * c
    _q2 = _c2 * (_c1 * a / cx)
    return MathGGA{:ol2_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ol2_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _r1_72) = _math_constants(Val(:ol2_x), _R)
    (; _q1, _q2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                return 1 + _r1_72 * _u1 + _q1 * fast_div(_v2, _c1 + 4 * _v2)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _q2 * (_math_rpow(_n_s, Val(4), Val(3)) * _v3))
end

_math_shape(::MathGGA{:ol2_x}) = _ChannelSum()
kind(::MathGGA{:ol2_x}) = :exchange
