# Written by gen/convert.jl from math/mgga/th_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:th_x}) = Val(:th_x)
_math_external(::Val{:th_x}) = ()
_math_defaults(::Val{:th_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:th_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:th_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:th_x}, ::Type{Float64}) = (; _c1 = -4.241150082346221, _r7_216 = 0.032407407407407406)
_math_constants(::Val{:th_x}, ::Type{Float32}) = (; _c1 = -4.24115f0, _r7_216 = 0.032407407f0)
_math_constants(::Val{:th_x}, ::Type{BigFloat}) = (; _c1 = big"-4.241150082346220871924568567427328893666178689156392858316175199615552148486398e+00", _r7_216 = big"3.240740740740740740740740740740740740740740740740740740740740740740740740740725e-02")

@inline function _math_construct(::Val{:th_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:th_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:th_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1, _r7_216) = _math_constants(Val(:th_x), _R)
    n_s = _s.n
    sigma_s = _s.sigma
    tau_s = _s.tau
    return (; energy = _c1 * (fast_div(n_s, tau_s)^2 * (n_s * tau_s + _r7_216 * sigma_s)))
end

_math_shape(::MathMGGA{:th_x}) = _ChannelSum()
kind(::MathMGGA{:th_x}) = :exchange
