# Written by gen/convert.jl from math/mgga/gvt4_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:gvt4_x}) = Val(:gvt4_x)
_math_external(::Val{:gvt4_x}) = ()
_math_defaults(::Val{:gvt4_x}, ::Type{Float64}) = (; a = -0.9800683, alpha_x = 0.00186726, b = -0.003556788, c = 0.006250326, d = -2.354518e-5, e = -0.0001282732, f = 0.0003574822)
_math_defaults(::Val{:gvt4_x}, ::Type{Float32}) = (; a = -0.9800683f0, alpha_x = 0.00186726f0, b = -0.003556788f0, c = 0.006250326f0, d = -2.354518f-5, e = -0.0001282732f0, f = 0.0003574822f0)
_math_defaults(::Val{:gvt4_x}, ::Type{BigFloat}) = (; a = big"-0.9800683", alpha_x = big"0.00186726", b = big"-0.003556788", c = big"0.006250326", d = big"-0.00002354518", e = big"-0.0001282732", f = big"0.0003574822")
_math_constants(::Val{:gvt4_x}, ::Type{Float64}) = (; cf = 9.115599744691194)
_math_constants(::Val{:gvt4_x}, ::Type{Float32}) = (; cf = 9.1156f0)
_math_constants(::Val{:gvt4_x}, ::Type{BigFloat}) = (; cf = big"9.115599744691194274576327519198610717030962763800148189452065747488365005961193e+00")

@inline function _math_construct(::Val{:gvt4_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathMGGA{:gvt4_x, _T, _P}(_q, (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathMGGA{:gvt4_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; cf) = _math_constants(Val(:gvt4_x), _R)
    (; a, alpha_x, b, c, d, e, f) = _f.params
    _n_s = _s.n
    _sigma_s = _s.sigma
    _tau_s = _s.tau
    _v1 = _sigma_s * _math_rpow(_n_s, Val(-8), Val(3))
    w = -cf + 2 * (_tau_s * _math_rpow(_n_s, Val(-5), Val(3)))
    g = 1 + alpha_x * (_v1 + w)
    h = fast_div(a, g) + fast_div(b * _v1 + c * w, g^2) + fast_div(d * _v1^2 + e * (_v1 * w) + f * w^2, g^3)
    return (; energy = _math_rpow(_n_s, Val(4), Val(3)) * h)
end

_math_shape(::MathMGGA{:gvt4_x}) = _ChannelSum()
kind(::MathMGGA{:gvt4_x}) = :exchange
