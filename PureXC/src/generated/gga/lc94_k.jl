# Written by gen/convert.jl from math/gga/lc94_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc94_k}) = Val(:lc94_k)
_math_external(::Val{:lc94_k}) = ()
_math_defaults(::Val{:lc94_k}, ::Type{Float64}) = (; a = 0.093907, al = 100.0, b = 76.32, c = 0.26608, d = -0.0809615, f = 5.7767e-5)
_math_defaults(::Val{:lc94_k}, ::Type{Float32}) = (; a = 0.093907f0, al = 100.0f0, b = 76.32f0, c = 0.26608f0, d = -0.0809615f0, f = 5.7767f-5)
_math_defaults(::Val{:lc94_k}, ::Type{BigFloat}) = (; a = big"0.093907", al = big"100.0", b = big"76.320", c = big"0.26608", d = big"-0.0809615", f = big"0.000057767")
_math_constants(::Val{:lc94_k}, ::Type{Float64}) = (; _c1 = 0.016455307846020558, _c2 = 4.557799872345597, _c3 = -0.016455307846020558, _c4 = 0.00027077715630730573, _c5 = 0.1282782438530422)
_math_constants(::Val{:lc94_k}, ::Type{Float32}) = (; _c1 = 0.016455308f0, _c2 = 4.5578f0, _c3 = -0.016455308f0, _c4 = 0.00027077715f0, _c5 = 0.12827824f0)
_math_constants(::Val{:lc94_k}, ::Type{BigFloat}) = (; _c1 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c2 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c3 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c4 = big"2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04", _c5 = big"1.282782438530421943003109254455883701295729654143265303235955781047127363146449e-01")

@inline function _math_construct(::Val{:lc94_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c3, _c4, _c5) = _math_constants(Val(:lc94_k), _R)
    (; a, al, b, f) = _q
    _q1 = _c3 * al
    _q2 = _c4 * f
    _q4 = (_c5 * b)^2
    _q3 = (_c5 * a) * (_c5 * b)
    return MathGGA{:lc94_k, _T, _P}((; _q..., _q1, _q2, _q4, _q3), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:lc94_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2) = _math_constants(Val(:lc94_k), _R)
    (; _q1, _q2, _q3, _q4, c, d) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v4 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _u1^2
                local _v3 = fast_div(_c1 * ((c + d * _math_exp(_q1 * _u1)) * _u1) - _q2 * _v2, 1 + _q3 * (_u1 * _b88_h(_q4 * _u1)) + _q2 * _v2)
                return _v3
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c2 * (_math_rpow(_n_s, Val(5), Val(3)) * (1 + _v4)))
end

_math_shape(::MathGGA{:lc94_k}) = _ChannelSum()
kind(::MathGGA{:lc94_k}) = :kinetic
