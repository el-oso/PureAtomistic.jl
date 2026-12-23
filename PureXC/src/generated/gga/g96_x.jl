# Written by gen/convert.jl from math/gga/g96_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:g96_x}) = Val(:g96_x)
_math_external(::Val{:g96_x}) = ()
_math_defaults(::Val{:g96_x}, ::Type{Float64}) = (; b = 0.0072992700729927005)
_math_defaults(::Val{:g96_x}, ::Type{Float32}) = (; b = 0.00729927f0)
_math_defaults(::Val{:g96_x}, ::Type{BigFloat}) = (; b = big"7.299270072992700729927007299270072992700729927007299270072992700729927007299261e-03")
_math_constants(::Val{:g96_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, Ax = 0.9305257363491001, _c3 = 21.765592370810616)
_math_constants(::Val{:g96_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, Ax = 0.9305257f0, _c3 = 21.765593f0)
_math_constants(::Val{:g96_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", Ax = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c3 = big"2.176559237081061420712893909170586878740879497711288690683861922465747817351624e+01")

@inline function _math_construct(::Val{:g96_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; Ax, _c3) = _math_constants(Val(:g96_x), _R)
    (; b) = _q
    _q1 = b / Ax
    _q2 = _c3 * _q1
    return MathGGA{:g96_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:g96_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:g96_x), _R)
    (; _q1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * (1 + _q1 * _math_rpow(_sigma_s * _math_rpow(_n_s, Val(-8), Val(3)), Val(3), Val(4)))))
end

@inline function _math_value(_f::MathGGA{:g96_x}, _s2)
    (; _q2) = _f.params
    return 1 + _q2 * _math_rpow(_s2, Val(3), Val(4))
end

_math_shape(::MathGGA{:g96_x}) = _ChannelSum()
kind(::MathGGA{:g96_x}) = :exchange
