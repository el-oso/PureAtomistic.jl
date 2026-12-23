# Written by gen/convert.jl from math/gga/fr_pw86_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:fr_pw86_k}) = Val(:fr_pw86_k)
_math_external(::Val{:fr_pw86_k}) = ()
_math_defaults(::Val{:fr_pw86_k}, ::Type{Float64}) = (; a = 2.208, b = 9.27, c = 0.2)
_math_defaults(::Val{:fr_pw86_k}, ::Type{Float32}) = (; a = 2.208f0, b = 9.27f0, c = 0.2f0)
_math_defaults(::Val{:fr_pw86_k}, ::Type{BigFloat}) = (; a = big"2.208", b = big"9.27", c = big"0.2")
_math_constants(::Val{:fr_pw86_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.016455307846020558, _c3 = 0.00027077715630730573, _c4 = 4.455721464706743e-6)
_math_constants(::Val{:fr_pw86_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.016455308f0, _c3 = 0.00027077715f0, _c4 = 4.4557214f-6)
_math_constants(::Val{:fr_pw86_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c4 = big"4.455721464706742703625339959686933221279427887863829304760432062488568869597198e-06")

@inline function _math_construct(::Val{:fr_pw86_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:fr_pw86_k), _R)
    (; a, b, c) = _q
    _q1 = _c2 * a
    _q2 = _c3 * b
    _q3 = _c4 * c
    return MathGGA{:fr_pw86_k, _T, _P}((; _q..., _q1, _q2, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:fr_pw86_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:fr_pw86_k), _R)
    (; _q1, _q2, _q3) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v2 = _math_through(@inline((_u1) -> _math_rpow(1 + _q1 * _u1 + _q2 * _u1^2 + _q3 * _u1^3, Val(1), Val(15))), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3)))
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * _v2))
end

_math_shape(::MathGGA{:fr_pw86_k}) = _ChannelSum()
kind(::MathGGA{:fr_pw86_k}) = :kinetic
