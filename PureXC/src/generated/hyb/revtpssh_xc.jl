# Written by gen/convert.jl from math/hyb/revtpssh_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:revtpssh_xc}) = Val(:revtpssh_xc)
_math_external(::Val{:revtpssh_xc}) = (:a0,)
_math_defaults(::Val{:revtpssh_xc}, ::Type{Float64}) = (; a0 = 0.1)
_math_defaults(::Val{:revtpssh_xc}, ::Type{Float32}) = (; a0 = 0.1f0)
_math_defaults(::Val{:revtpssh_xc}, ::Type{BigFloat}) = (; a0 = big"0.10")

@inline function _math_construct(::Val{:revtpssh_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:revtpss_x), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:revtpss_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
