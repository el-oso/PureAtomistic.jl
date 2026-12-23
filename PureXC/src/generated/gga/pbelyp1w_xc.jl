# Written by gen/convert.jl from math/gga/pbelyp1w_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbelyp1w_xc}) = Val(:pbelyp1w_xc)
_math_external(::Val{:pbelyp1w_xc}) = ()
_math_defaults(::Val{:pbelyp1w_xc}, ::Type{Float64}) = (; ag = 0.74)
_math_defaults(::Val{:pbelyp1w_xc}, ::Type{Float32}) = (; ag = 0.74f0)
_math_defaults(::Val{:pbelyp1w_xc}, ::Type{BigFloat}) = (; ag = big"7.400000000000000000000000000000000000000000000000000000000000000000000000000031e-01")

@inline function _math_construct(::Val{:pbelyp1w_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; ag) = _q
    return MathMix(XC(((1 - ag, _math_semilocal(lda_c_vwn(_T))), (convert(_R, 1), _math_semilocal(pbe_x(_T))), (ag, _math_semilocal(lyp_c(_T))))), (), nothing)
end
