# Written by gen/convert.jl from math/hyb/tpssh_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:tpssh_xc}) = Val(:tpssh_xc)
_math_external(::Val{:tpssh_xc}) = (:a0,)
_math_defaults(::Val{:tpssh_xc}, ::Type{Float64}) = (; a0 = 0.1)
_math_defaults(::Val{:tpssh_xc}, ::Type{Float32}) = (; a0 = 0.1f0)
_math_defaults(::Val{:tpssh_xc}, ::Type{BigFloat}) = (; a0 = big"0.10")
_math_file(::Val{:tpss0_xc}) = Val(:tpssh_xc)
_math_external(::Val{:tpss0_xc}) = (:a0,)
_math_defaults(::Val{:tpss0_xc}, ::Type{Float64}) = (; a0 = 0.25)
_math_defaults(::Val{:tpss0_xc}, ::Type{Float32}) = (; a0 = 0.25f0)
_math_defaults(::Val{:tpss0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25")

@inline function _math_construct(::Val{:tpssh_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(tpss_x(_T))), (convert(_R, 1), _math_semilocal(tpss_c(_T))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
