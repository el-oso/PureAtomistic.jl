# Written by gen/convert.jl from math/hyb/lc_pbeop_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc_pbeop_xc}) = Val(:lc_pbeop_xc)
_math_external(::Val{:lc_pbeop_xc}) = (:omega,)
_math_defaults(::Val{:lc_pbeop_xc}, ::Type{Float64}) = (; omega = 0.33)
_math_defaults(::Val{:lc_pbeop_xc}, ::Type{Float32}) = (; omega = 0.33f0)
_math_defaults(::Val{:lc_pbeop_xc}, ::Type{BigFloat}) = (; omega = big"0.33")

@inline function _math_construct(::Val{:lc_pbeop_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:op_pbe_c), _T, _P))), (convert(_R, 1), _math_semilocal(_math_build(Val(:ityh_pbe_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(1, -1, omega),), nothing)
end
