# Written by gen/convert.jl from math/mgga/rlda_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:rlda_x}) = Val(:rlda_x)
_math_external(::Val{:rlda_x}) = ()
_math_defaults(::Val{:rlda_x}, ::Type{Float64}) = (; pref = 1.0)
_math_defaults(::Val{:rlda_x}, ::Type{Float32}) = (; pref = 1.0f0)
_math_defaults(::Val{:rlda_x}, ::Type{BigFloat}) = (; pref = big"1.0")
_math_constants(::Val{:rlda_x}, ::Type{Float64}) = (; _c1 = 47.1238898038469)
_math_constants(::Val{:rlda_x}, ::Type{Float32}) = (; _c1 = 47.12389f0)
_math_constants(::Val{:rlda_x}, ::Type{BigFloat}) = (; _c1 = big"4.712388980384689857693965074919254326295754099062658731462416888461724609429304e+01")

@inline function _math_construct(::Val{:rlda_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:rlda_x), _R)
    (; pref) = _q
    _q1 = _c1 * pref
    return MathLaplacian{:rlda_x, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:rlda_x}, _s::MathChannel)
    (; _q1) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    tau_s = _s.tau
    return (; energy = _q1 * fast_div(n_s^3, lapl_s - 8 * tau_s))
end

_math_shape(::MathLaplacian{:rlda_x}) = _ChannelSum()
kind(::MathLaplacian{:rlda_x}) = :exchange

_math_uses_tau(::MathLaplacian{:rlda_x}) = Val(true)
