# Written by gen/convert.jl from math/gga/ol2_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:ol2_k}) = Val(:ol2_k)
_math_external(::Val{:ol2_k}) = ()
_math_defaults(::Val{:ol2_k}, ::Type{Float64}) = (; D = 0.0887)
_math_defaults(::Val{:ol2_k}, ::Type{Float32}) = (; D = 0.0887f0)
_math_defaults(::Val{:ol2_k}, ::Type{BigFloat}) = (; D = big"0.0887")
_math_constants(::Val{:ol2_k}, ::Type{Float64}) = (; _r1_72 = 0.013888888888888888, _c1 = 1.2599210498948732, _c2 = 0.21940410461360743, CF = 4.557799872345597, _c4 = 1.5874010519681996)
_math_constants(::Val{:ol2_k}, ::Type{Float32}) = (; _r1_72 = 0.013888889f0, _c1 = 1.2599211f0, _c2 = 0.2194041f0, CF = 4.5578f0, _c4 = 1.587401f0)
_math_constants(::Val{:ol2_k}, ::Type{BigFloat}) = (; _r1_72 = big"1.388888888888888888888888888888888888888888888888888888888888888888888888888886e-02", _c1 = big"1.259921049894873164767210607278228350570251464701507980081975112155299676513956e+00", _c2 = big"2.194041046136074334279731332855673864219669117561981130786455881979569809668721e-01", CF = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c4 = big"1.587401051968199474751705639272308260391493327899853009808285761825216505624223e+00")

@inline function _math_construct(::Val{:ol2_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4) = _math_constants(Val(:ol2_k), _R)
    (; D) = _q
    _q1 = _c4 * D
    return MathGGA{:ol2_k, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:ol2_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; CF, _c1, _c2, _r1_72) = _math_constants(Val(:ol2_k), _R)
    (; _q1) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_sqrt(_u1)
                return _r1_72 * _u1 + _q1 * fast_div(_v2, _c1 + 4 * _v2)
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    F = 1 + _c2 * _v3
    return (; energy = CF * (_math_rpow(_n_s, Val(5), Val(3)) * F))
end

_math_shape(::MathGGA{:ol2_k}) = _ChannelSum()
kind(::MathGGA{:ol2_k}) = :kinetic
