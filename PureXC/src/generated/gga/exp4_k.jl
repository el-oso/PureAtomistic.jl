# Written by gen/convert.jl from math/gga/exp4_k.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:exp4_k}) = Val(:exp4_k)
_math_external(::Val{:exp4_k}) = ()
_math_defaults(::Val{:exp4_k}, ::Type{Float64}) = (; a1 = 199.81, a2 = 4.3476, c1 = 0.8524, c2 = 1.2264)
_math_defaults(::Val{:exp4_k}, ::Type{Float32}) = (; a1 = 199.81f0, a2 = 4.3476f0, c1 = 0.8524f0, c2 = 1.2264f0)
_math_defaults(::Val{:exp4_k}, ::Type{BigFloat}) = (; a1 = big"199.81", a2 = big"4.3476", c1 = big"0.8524", c2 = big"1.2264")
_math_constants(::Val{:exp4_k}, ::Type{Float64}) = (; _c1 = 4.557799872345597, _c2 = -0.016455307846020558, _c3 = -0.00027077715630730573)
_math_constants(::Val{:exp4_k}, ::Type{Float32}) = (; _c1 = 4.5578f0, _c2 = -0.016455308f0, _c3 = -0.00027077715f0)
_math_constants(::Val{:exp4_k}, ::Type{BigFloat}) = (; _c1 = big"4.557799872345597137288163759599305358515481381900074094726032873744182502980597e+00", _c2 = big"-1.645530784602055750709798499641755398164751838171485848089841911484677357251551e-02", _c3 = big"-2.707771563073057199316877690157781995561749972074476089189616417811933436259943e-04")

@inline function _math_construct(::Val{:exp4_k}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c2, _c3) = _math_constants(Val(:exp4_k), _R)
    (; a1, a2) = _q
    _q1 = _c2 * a1
    _q2 = _c3 * a2
    return MathGGA{:exp4_k, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d))
end

@inline function _math_channel(_f::MathGGA{:exp4_k}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:exp4_k), _R)
    (; _q1, _q2, c1, c2) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _v3 = _math_through(
        @inline(
            function (_u1)
                local _v2 = c1 * (1 - _math_exp(_q1 * _u1)) + c2 * (1 - _math_exp(_q2 * _u1^2))
                return _v2
            end
        ), _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    )
    return (; energy = _c1 * (_math_rpow(_n_s, Val(5), Val(3)) * _v3))
end

_math_shape(::MathGGA{:exp4_k}) = _ChannelSum()
kind(::MathGGA{:exp4_k}) = :kinetic
