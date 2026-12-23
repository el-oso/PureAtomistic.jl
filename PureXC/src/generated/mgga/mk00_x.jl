# Written by gen/convert.jl from math/mgga/mk00_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mk00_x}) = Val(:mk00_x)
_math_external(::Val{:mk00_x}) = ()
_math_defaults(::Val{:mk00_x}, ::Type{Float64}) = (; pref = 0.8)
_math_defaults(::Val{:mk00_x}, ::Type{Float32}) = (; pref = 0.8f0)
_math_defaults(::Val{:mk00_x}, ::Type{BigFloat}) = (; pref = big"8.000000000000000000000000000000000000000000000000000000000000000000000000000017e-01")
_math_constants(::Val{:mk00_x}, ::Type{Float64}) = (; _r1_4 = 0.25, _c1 = -11.780972450961725)
_math_constants(::Val{:mk00_x}, ::Type{Float32}) = (; _r1_4 = 0.25f0, _c1 = -11.7809725f0)
_math_constants(::Val{:mk00_x}, ::Type{BigFloat}) = (; _r1_4 = big"2.5e-01", _c1 = big"-1.178097245096172464423491268729813581573938524765664682865604222115431152357326e+01")

@inline function _math_construct(::Val{:mk00_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:mk00_x), _R)
    (; pref) = _q
    _q1 = _c1 * pref
    return MathLaplacian{:mk00_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:mk00_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _r1_4) = _math_constants(Val(:mk00_x), _R)
    (; _q1) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    tau_s = _s.tau
    _v1 = _math_rpow(n_s, Val(-5), Val(3))
    return (; energy = _q1 * fast_div(_math_rpow(n_s, Val(4), Val(3)), 2 * (tau_s * _v1) - _r1_4 * (lapl_s * _v1)))
end

_math_shape(::MathLaplacian{:mk00_x}) = _ChannelSum()
kind(::MathLaplacian{:mk00_x}) = :exchange

_math_uses_tau(::MathLaplacian{:mk00_x}) = Val(true)
