# Written by gen/convert.jl from math/gga/tkvln_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tkvln_k}) = Val(:tkvln_k)
_math_external(::Val{:tkvln_k}) = ()
_math_defaults(::Val{:tkvln_k}, ::Type{Float64}) = (; A0 = 0.04596, A1 = 0.0065545, A2 = 0.00023131)
_math_defaults(::Val{:tkvln_k}, ::Type{Float32}) = (; A0 = 0.04596f0, A1 = 0.0065545f0, A2 = 0.00023131f0)
_math_defaults(::Val{:tkvln_k}, ::Type{BigFloat}) = (; A0 = big"0.045960", A1 = big"0.0065545", A2 = big"0.00023131")
_math_constants(::Val{:tkvln_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _r1_8 = 0.125)
_math_constants(::Val{:tkvln_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _r1_8 = 0.125f0)
_math_constants(::Val{:tkvln_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _r1_8 = big"1.25e-01")

@inline function _math_construct(::Val{:tkvln_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathGGA{:tkvln_k, _T, _P}(_q, (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:tkvln_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _r1_8) = _math_constants(Val(:tkvln_k), _R)
    (; A0, A1, A2) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local L_s = fast_log(2 * _u1)
                return (_math_rpow(_u1, Val(5), Val(3)), _u1 * (A0 + A1 * L_s + A2 * L_s^2))
            end
        ), n_s
    )
    _v3 = _v2[1]
    _v4 = _v2[2]
    return (; energy = _c1 * _v3 + _r1_8 * fast_div(sigma_s, n_s) + _v4)
end

_math_shape(::MathGGA{:tkvln_k}) = _ChannelSum()
kind(::MathGGA{:tkvln_k}) = :kinetic
