# Written by gen/convert.jl from math/gga/sogga11_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:sogga11_x}) = Val(:sogga11_x)
_math_external(::Val{:sogga11_x}) = ()
_math_defaults(::Val{:sogga11_x}, ::Type{Float64}) = (; hf = 0.0, kappa = 0.552, mu = 0.12345679012345678, ca = (0.5, -2.95535, 15.7974, -91.1804, 96.203, 0.18683), cb = (0.5, 3.50743, -12.9523, 49.787, -33.2545, -11.1396))
_math_defaults(::Val{:sogga11_x}, ::Type{Float32}) = (; hf = 0.0f0, kappa = 0.552f0, mu = 0.12345679f0, ca = (0.5f0, -2.95535f0, 15.7974f0, -91.1804f0, 96.203f0, 0.18683f0), cb = (0.5f0, 3.50743f0, -12.9523f0, 49.787f0, -33.2545f0, -11.1396f0))
_math_defaults(::Val{:sogga11_x}, ::Type{BigFloat}) = (; hf = big"0.0", kappa = big"0.552", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", ca = (big"0.50000", big"-2.95535", big"15.7974", big"-91.1804", big"96.2030", big"0.18683"), cb = (big"0.50000", big"3.50743", big"-12.9523", big"49.7870", big"-33.2545", big"-11.1396"))
_math_file(::Val{:sogga11_x_x}) = Val(:sogga11_x)
_math_external(::Val{:sogga11_x_x}) = ()
_math_defaults(::Val{:sogga11_x_x}, ::Type{Float64}) = (; hf = 0.4015, kappa = 0.552, mu = 0.12345679012345678, ca = (0.29925, 3.21638, -3.55605, 7.65852, -11.283, 5.25813), cb = (0.29925, -2.88595, 3.23617, -2.45393, -3.75495, 3.96613))
_math_defaults(::Val{:sogga11_x_x}, ::Type{Float32}) = (; hf = 0.4015f0, kappa = 0.552f0, mu = 0.12345679f0, ca = (0.29925f0, 3.21638f0, -3.55605f0, 7.65852f0, -11.283f0, 5.25813f0), cb = (0.29925f0, -2.88595f0, 3.23617f0, -2.45393f0, -3.75495f0, 3.96613f0))
_math_defaults(::Val{:sogga11_x_x}, ::Type{BigFloat}) = (; hf = big"0.4015", kappa = big"0.552", mu = big"1.234567901234567901234567901234567901234567901234567901234567901234567901234566e-01", ca = (big"0.29925", big"3.21638", big"-3.55605", big"7.65852", big"-11.2830", big"5.25813"), cb = (big"0.29925", big"-2.88595", big"3.23617", big"-2.45393", big"-3.75495", big"3.96613"))
_math_constants(::Val{:sogga11_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, _c2 = 0.016455307846020558)
_math_constants(::Val{:sogga11_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, _c2 = 0.016455308f0)
_math_constants(::Val{:sogga11_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", _c2 = big"1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02")

@inline function _math_construct(::Val{:sogga11_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2) = _math_constants(Val(:sogga11_x), _R)
    (; kappa, mu) = _q
    _q1 = _c2 * mu / kappa
    _q2 = -_q1
    return MathGGA{:sogga11_x, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:sogga11_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:sogga11_x), _R)
    (; _q1, _q2, ca, cb) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _y_ = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    _v2 = _math_through(
        @inline(
            function (_u1)
                local y = _q1 * _u1
                return _math_poly(_q1 * fast_div(_u1, 1 + y), ca) + _math_poly(-_math_expm1(_q2 * _u1), cb)
            end
        ), _y_
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(4), Val(3)) * _v2))
end

_math_shape(::MathGGA{:sogga11_x}) = _ChannelSum()
kind(::MathGGA{:sogga11_x}) = :exchange

@inline function _math_exchange_terms(_f::MathGGA{:sogga11_x, _T, _P}) where {_T, _P}
    (; hf) = _f.params
    return (AttenuatedExchange{:erf, _T}(hf, 0, 0),)
end
