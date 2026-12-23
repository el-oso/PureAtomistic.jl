# Written by gen/convert.jl from math/hyb/pw6b95_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pw6b95_xc}) = Val(:pw6b95_xc)
_math_external(::Val{:pw6b95_xc}) = ()
_math_defaults(::Val{:pw6b95_xc}, ::Type{Float64}) = (; a0 = 0.28, b = 0.00538, c = 1.7382, c_os = 0.00262, c_ss = 0.03668, d = 3.8901)
_math_defaults(::Val{:pw6b95_xc}, ::Type{Float32}) = (; a0 = 0.28f0, b = 0.00538f0, c = 1.7382f0, c_os = 0.00262f0, c_ss = 0.03668f0, d = 3.8901f0)
_math_defaults(::Val{:pw6b95_xc}, ::Type{BigFloat}) = (; a0 = big"0.28", b = big"0.00538", c = big"1.7382", c_os = big"0.00262", c_ss = big"0.03668", d = big"3.8901")
_math_file(::Val{:pwb6k_xc}) = Val(:pw6b95_xc)
_math_external(::Val{:pwb6k_xc}) = ()
_math_defaults(::Val{:pwb6k_xc}, ::Type{Float64}) = (; a0 = 0.46, b = 0.00539, c = 1.7077, c_os = 0.00353, c_ss = 0.0412, d = 4.0876)
_math_defaults(::Val{:pwb6k_xc}, ::Type{Float32}) = (; a0 = 0.46f0, b = 0.00539f0, c = 1.7077f0, c_os = 0.00353f0, c_ss = 0.0412f0, d = 4.0876f0)
_math_defaults(::Val{:pwb6k_xc}, ::Type{BigFloat}) = (; a0 = big"0.46", b = big"0.00539", c = big"1.7077", c_os = big"0.00353", c_ss = big"0.04120", d = big"4.0876")
_math_constants(::Val{:pw6b95_xc}, ::Type{Float64}) = (; tail = 1.0e-6, _c1 = 1.0746613026776463e-6, _c2 = 1.0746613026776464, b_ge = 0.0018903811666999262, _c4 = -0.9305257363491001)
_math_constants(::Val{:pw6b95_xc}, ::Type{Float32}) = (; tail = 1.0f-6, _c1 = 1.0746613f-6, _c2 = 1.0746613f0, b_ge = 0.0018903812f0, _c4 = -0.9305257f0)
_math_constants(::Val{:pw6b95_xc}, ::Type{BigFloat}) = (; tail = big"1.000000000000000000000000000000000000000000000000000000000000000000000000000004e-06", _c1 = big"1.074661302677646427144644564426189959296409381549241037128194716919300643371423e-06", _c2 = big"1.074661302677646427144644564426189959296409381549241037128194716919300643371426e+00", b_ge = big"1.890381166699926213072127067451501784318011991192567502741574230037974224726592e-03", _c4 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:pw6b95_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c4, b_ge) = _math_constants(Val(:pw6b95_xc), _R)
    (; a0, b, c, c_os, c_ss) = _q
    _q1 = b - b_ge
    _q2 = -c
    _q3 = 6 * b
    _q4 = _c4 * (1 - a0)
    return MathMGGA{:pw6b95_xc, _T, _P}((; _q..., _q1, _q2, _q3, _q4), (; dyn = _math_build(Val(:bc95_c), _P, _P, (; c_os = c_os, c_ss = c_ss))), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:pw6b95_xc}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _c2, tail) = _math_constants(Val(:pw6b95_xc), _R)
    (; _q1, _q2, _q3, _q4, b, d) = _f.params
    n_s = _s.n
    sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = _math_pow(fast_sqrt(_u1), d)
                local num_s = b * _u1 - _q1 * (_u1 * _math_exp(_q2 * _u1)) - tail * _v2
                local den_s = 1 + _q3 * (_u1 * _b88_h(_u1)) + _c1 * _v2
                return fast_div(num_s, den_s)
            end
        ), sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    )
    return (; energy = _q4 * (_math_rpow(n_s, Val(4), Val(3)) * (1 + _c2 * _v3)))
end

@inline function _math_total(_f::MathMGGA{:pw6b95_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.dyn, _p)
end

@inline function _math_total(_f::MathMGGA{:pw6b95_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    n = _p.n
    return n * _component_per_particle(_c.dyn, _p)
end

_math_shape(::MathMGGA{:pw6b95_xc}) = _ChannelsAndTotal()
kind(::MathMGGA{:pw6b95_xc}) = :exchange_correlation

@inline function _math_exchange_terms(_f::MathMGGA{:pw6b95_xc, _T, _P}) where {_T, _P}
    (; a0) = _f.params
    return (AttenuatedExchange{:erf, _T}(a0, 0, 0),)
end
