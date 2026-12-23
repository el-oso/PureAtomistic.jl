# Written by gen/convert.jl from math/hyb/r2scanh_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:r2scanh_xc}) = Val(:r2scanh_xc)
_math_external(::Val{:r2scanh_xc}) = ()
_math_defaults(::Val{:r2scanh_xc}, ::Type{Float64}) = (; a0 = 0.1)
_math_defaults(::Val{:r2scanh_xc}, ::Type{Float32}) = (; a0 = 0.1f0)
_math_defaults(::Val{:r2scanh_xc}, ::Type{BigFloat}) = (; a0 = big"0.10")
_math_file(::Val{:r2scan0_xc}) = Val(:r2scanh_xc)
_math_external(::Val{:r2scan0_xc}) = ()
_math_defaults(::Val{:r2scan0_xc}, ::Type{Float64}) = (; a0 = 0.25)
_math_defaults(::Val{:r2scan0_xc}, ::Type{Float32}) = (; a0 = 0.25f0)
_math_defaults(::Val{:r2scan0_xc}, ::Type{BigFloat}) = (; a0 = big"0.25")
_math_file(::Val{:r2scan50_xc}) = Val(:r2scanh_xc)
_math_external(::Val{:r2scan50_xc}) = ()
_math_defaults(::Val{:r2scan50_xc}, ::Type{Float64}) = (; a0 = 0.5)
_math_defaults(::Val{:r2scan50_xc}, ::Type{Float32}) = (; a0 = 0.5f0)
_math_defaults(::Val{:r2scan50_xc}, ::Type{BigFloat}) = (; a0 = big"0.50")

@inline function _math_construct(::Val{:r2scanh_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; a0) = _q
    return MathMix(XC(((1 - a0, _math_semilocal(_math_build(Val(:r2scan_x), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:r2scan_c), _T, _P))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
