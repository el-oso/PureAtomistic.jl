# Written by gen/convert.jl from math/gga/gr_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gr_k}) = Val(:gr_k)
_math_external(::Val{:gr_k}) = (:electrons,)
_math_defaults(::Val{:gr_k}, ::Type{Float64}) = (; electrons = 1.0)
_math_defaults(::Val{:gr_k}, ::Type{Float32}) = (; electrons = 1.0f0)
_math_defaults(::Val{:gr_k}, ::Type{BigFloat}) = (; electrons = big"1.0")
_math_constants(::Val{:gr_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.02742551307670093, C0 = 1.0154912975632593, _c4 = 0.1495340580311015)
_math_constants(::Val{:gr_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.027425513f0, C0 = 1.0154912f0, _c4 = 0.14953406f0)
_math_constants(::Val{:gr_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"2.742551307670092917849664166069592330274586396952476413483069852474462262085901e-02", C0 = big"1.015491297563259267239386001491459489485126919174534528868842025483521345040201e+00", _c4 = big"1.495340580311014953873156862185362258290676276279735575360856939969370658395152e-01")

@inline function _math_construct(::Val{:gr_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; C0, _c4) = _math_constants(Val(:gr_k), _R)
    (; electrons) = _q
    _gamma_n_p = (1 - 2 / electrons) * (1 - C0 / cbrt(electrons) - _c4 * _math_low_power(electrons, 2, 3))
    return MathGGA{:gr_k, _T, _P}((; _q..., _gamma_n_p), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:gr_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:gr_k), _R)
    (; _gamma_n_p) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * (_gamma_n_p + _c2 * (_sigma_s * _math_rpow(_n_s, Val(-8), Val(3))))))
end

_math_shape(::MathGGA{:gr_k}) = _ChannelSum()
kind(::MathGGA{:gr_k}) = :kinetic
