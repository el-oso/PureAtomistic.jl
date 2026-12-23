# Written by gen/convert.jl from math/gga/absp1_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:absp1_k}) = Val(:absp1_k)
_math_external(::Val{:absp1_k}) = (:electrons,)
_math_defaults(::Val{:absp1_k}, ::Type{Float64}) = (; c = 1.412, electrons = 1.0)
_math_defaults(::Val{:absp1_k}, ::Type{Float32}) = (; c = 1.412f0, electrons = 1.0f0)
_math_defaults(::Val{:absp1_k}, ::Type{BigFloat}) = (; c = big"1.412", electrons = big"1.0")
_math_file(::Val{:absp2_k}) = Val(:absp1_k)
_math_external(::Val{:absp2_k}) = (:electrons,)
_math_defaults(::Val{:absp2_k}, ::Type{Float64}) = (; c = 1.332, electrons = 1.0)
_math_defaults(::Val{:absp2_k}, ::Type{Float32}) = (; c = 1.332f0, electrons = 1.0f0)
_math_defaults(::Val{:absp2_k}, ::Type{BigFloat}) = (; c = big"1.332", electrons = big"1.0")
_math_constants(::Val{:absp1_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.02742551307670093)
_math_constants(::Val{:absp1_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.027425513f0)
_math_constants(::Val{:absp1_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02")

@inline function _math_construct(::Val{:absp1_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; c, electrons) = _q
    _gamma_n_p = 1 - c / cbrt(electrons)
    return MathGGA{:absp1_k, _T, _P}((; _q..., _gamma_n_p), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:absp1_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:absp1_k), _R)
    (; _gamma_n_p) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (_gamma_n_p + _c2 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))))))
end

_math_shape(::MathGGA{:absp1_k}) = _ChannelSum()
kind(::MathGGA{:absp1_k}) = :kinetic
