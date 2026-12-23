# Written by gen/convert.jl from math/hyb/lc_blyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc_blyp_xc}) = Val(:lc_blyp_xc)
_math_density(::Val{:lc_blyp_xc}) = 1.0e-14
_math_external(::Val{:lc_blyp_xc}) = (:omega,)
_math_defaults(::Val{:lc_blyp_xc}, ::Type{Float64}) = (; omega = 0.33)
_math_defaults(::Val{:lc_blyp_xc}, ::Type{Float32}) = (; omega = 0.33f0)
_math_defaults(::Val{:lc_blyp_xc}, ::Type{BigFloat}) = (; omega = big"0.33")
_math_file(::Val{:lc_blyp_ea_xc}) = Val(:lc_blyp_xc)
_math_density(::Val{:lc_blyp_ea_xc}) = 1.0e-14
_math_external(::Val{:lc_blyp_ea_xc}) = (:omega,)
_math_defaults(::Val{:lc_blyp_ea_xc}, ::Type{Float64}) = (; omega = 0.3)
_math_defaults(::Val{:lc_blyp_ea_xc}, ::Type{Float32}) = (; omega = 0.3f0)
_math_defaults(::Val{:lc_blyp_ea_xc}, ::Type{BigFloat}) = (; omega = big"0.30")

@inline function _math_construct(::Val{:lc_blyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(lyp_c(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:ityh_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(1, -1, omega),), nothing)
end
