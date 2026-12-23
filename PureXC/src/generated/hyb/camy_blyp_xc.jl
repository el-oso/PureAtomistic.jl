# Written by gen/convert.jl from math/hyb/camy_blyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:camy_blyp_xc}) = Val(:camy_blyp_xc)
_math_external(::Val{:camy_blyp_xc}) = (:w, :omega)
_math_defaults(::Val{:camy_blyp_xc}, ::Type{Float64}) = (; omega = 0.44, w = 0.8)
_math_defaults(::Val{:camy_blyp_xc}, ::Type{Float32}) = (; omega = 0.44f0, w = 0.8f0)
_math_defaults(::Val{:camy_blyp_xc}, ::Type{BigFloat}) = (; omega = big"0.44", w = big"0.80")
_math_file(::Val{:lcy_blyp_xc}) = Val(:camy_blyp_xc)
_math_external(::Val{:lcy_blyp_xc}) = (:w, :omega)
_math_defaults(::Val{:lcy_blyp_xc}, ::Type{Float64}) = (; omega = 0.75, w = 1.0)
_math_defaults(::Val{:lcy_blyp_xc}, ::Type{Float32}) = (; omega = 0.75f0, w = 1.0f0)
_math_defaults(::Val{:lcy_blyp_xc}, ::Type{BigFloat}) = (; omega = big"0.75", w = big"1.0")

@inline function _math_construct(::Val{:camy_blyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega, w) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(lyp_c(_T))), (w, _math_semilocal(_math_build(Val(:sfat_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:yukawa, _T}(1, -w, omega),), nothing)
end
