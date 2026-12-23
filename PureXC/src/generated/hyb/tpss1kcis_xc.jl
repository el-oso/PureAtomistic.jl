# Written by gen/convert.jl from math/hyb/tpss1kcis_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpss1kcis_xc}) = Val(:tpss1kcis_xc)
_math_external(::Val{:tpss1kcis_xc}) = ()
_math_defaults(::Val{:tpss1kcis_xc}, ::Type{Float64}) = (; a0 = 0.13)
_math_defaults(::Val{:tpss1kcis_xc}, ::Type{Float32}) = (; a0 = 0.13f0)
_math_defaults(::Val{:tpss1kcis_xc}, ::Type{BigFloat}) = (; a0 = big"0.13")

@inline function _math_construct(::Val{:tpss1kcis_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(tpss_x(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:kcis_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
