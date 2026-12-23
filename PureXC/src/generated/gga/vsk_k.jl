# Written by gen/convert.jl from math/gga/vsk_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:vsk_k}) = Val(:vsk_k)
_math_density(::Val{:vsk_k}) = 1.0e-14
_math_external(::Val{:vsk_k}) = ()
_math_defaults(::Val{:vsk_k}, ::Type{Float64}) = (; a1 = 0.95, a2 = 0.05, b = 0.396)
_math_defaults(::Val{:vsk_k}, ::Type{Float32}) = (; a1 = 0.95f0, a2 = 0.05f0, b = 0.396f0)
_math_defaults(::Val{:vsk_k}, ::Type{BigFloat}) = (; a1 = big"0.95", a2 = big"0.05", b = big"0.396")
_math_constants(::Val{:vsk_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = 0.0030472792307445476, _c3 = 2.5467086560966753e-7, _c4 = 9.285910710127082e-6)
_math_constants(::Val{:vsk_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = 0.0030472793f0, _c3 = 2.5467085f-7, _c4 = 9.285911f-6)
_math_constants(::Val{:vsk_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"3.047279230744547686499626851188435922527318218836084903870077613860513624539875e-03", _c3 = big"2.546708656096675070659202080296601063831405971572833393210123492506040734794911e-07", _c4 = big"9.285910710127082302184079870225589833888031454302044201610481542564929479629477e-06")

@inline function _math_construct(::Val{:vsk_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3, _c4) = _math_constants(Val(:vsk_k), _R)
    (; a1, a2, b) = _q
    _q1 = _c2 * a1
    _q2 = _c3 * b
    _q3 = _c2 * a2
    _q4 = _c4 * b
    return MathGGA{:vsk_k, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:vsk_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:vsk_k), _R)
    (; _q1, _q2, _q3, _q4) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _x_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = fast_div(1 + _q1 * _u1 + _q2 * _u1^3, 1 - _q3 * _u1 + _q4 * _u1^2)
                return _v2
            end
        ), _x_
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * _v3))
end

_math_shape(::MathGGA{:vsk_k}) = _ChannelSum()
kind(::MathGGA{:vsk_k}) = :kinetic
