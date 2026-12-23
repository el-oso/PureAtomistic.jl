# Written by gen/convert.jl from math/gga/ludena_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ludena_k}) = Val(:ludena_k)
_math_external(::Val{:ludena_k}) = (:electrons,)
_math_defaults(::Val{:ludena_k}, ::Type{Float64}) = (; electrons = 1.0)
_math_defaults(::Val{:ludena_k}, ::Type{Float32}) = (; electrons = 1.0f0)
_math_defaults(::Val{:ludena_k}, ::Type{BigFloat}) = (; electrons = big"1.0")
_math_constants(::Val{:ludena_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.02742551307670093, _c3 = 26.266373756325503)
_math_constants(::Val{:ludena_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.027425513f0, _c3 = 26.266375f0)
_math_constants(::Val{:ludena_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", _c3 = big"2.626637375632550203545384005433216593719334111717626470596881682902543935090231e+01")

@inline function _math_construct(::Val{:ludena_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3) = _math_constants(Val(:ludena_k), _R)
    (; electrons) = _q
    _gamma_n_p = _c3 * (1 - 1 / electrons^2)
    return MathGGA{:ludena_k, _T, _P}((; _q..., _gamma_n_p), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ludena_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:ludena_k), _R)
    (; _gamma_n_p) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (_gamma_n_p + _c2 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))))))
end

_math_shape(::MathGGA{:ludena_k}) = _ChannelSum()
kind(::MathGGA{:ludena_k}) = :kinetic
