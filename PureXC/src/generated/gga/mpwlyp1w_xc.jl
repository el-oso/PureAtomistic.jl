# Written by gen/convert.jl from math/gga/mpwlyp1w_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:mpwlyp1w_xc}) = Val(:mpwlyp1w_xc)
_math_external(::Val{:mpwlyp1w_xc}) = ()
_math_defaults(::Val{:mpwlyp1w_xc}, ::Type{Float64}) = (; ac = 0.88)
_math_defaults(::Val{:mpwlyp1w_xc}, ::Type{Float32}) = (; ac = 0.88f0)
_math_defaults(::Val{:mpwlyp1w_xc}, ::Type{BigFloat}) = (; ac = big"8.800000000000000000000000000000000000000000000000000000000000000000000000000028e-01")

@inline function _math_construct(::Val{:mpwlyp1w_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; ac) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(mpw91_x(_T))), (1 - ac, _math_semilocal(lda_c_vwn(_T))), (ac, _math_semilocal(lyp_c(_T))))), (), nothing)
end
