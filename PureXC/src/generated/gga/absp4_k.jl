# Written by gen/convert.jl from math/gga/absp4_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:absp4_k}) = Val(:absp4_k)
_math_external(::Val{:absp4_k}) = (:electrons,)
_math_defaults(::Val{:absp4_k}, ::Type{Float64}) = (; c = 1.332, electrons = 1.0)
_math_defaults(::Val{:absp4_k}, ::Type{Float32}) = (; c = 1.332f0, electrons = 1.0f0)
_math_defaults(::Val{:absp4_k}, ::Type{BigFloat}) = (; c = big"1.332", electrons = big"1.0")
_math_constants(::Val{:absp4_k}, ::Type{Float64}) = (; _c1 = 0.02742551307670093, _c2 = 4.557799872345597)
_math_constants(::Val{:absp4_k}, ::Type{Float32}) = (; _c1 = 0.027425513f0, _c2 = 4.5578f0)
_math_constants(::Val{:absp4_k}, ::Type{BigFloat}) = (; _c1 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00")

@inline function _math_construct(::Val{:absp4_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:absp4_k), _R)
    (; c, electrons) = _q
    _q1 = _c2 * (1 / (1 + c / cbrt(electrons)))
    return MathGGA{:absp4_k, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:absp4_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:absp4_k), _R)
    (; _q1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    return (; energy = _q1 * (_math_rpow(_n_s, Val(5), Val(3)) * (1 + _c1 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))))))
end

_math_shape(::MathGGA{:absp4_k}) = _ChannelSum()
kind(::MathGGA{:absp4_k}) = :kinetic
