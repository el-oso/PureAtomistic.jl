# Written by gen/convert.jl from math/gga/xlyp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:xlyp_xc}) = Val(:xlyp_xc)
_math_external(::Val{:xlyp_xc}) = ()
_math_defaults(::Val{:xlyp_xc}, ::Type{Float64}) = (; c1 = 0.722, c2 = 0.347)
_math_defaults(::Val{:xlyp_xc}, ::Type{Float32}) = (; c1 = 0.722f0, c2 = 0.347f0)
_math_defaults(::Val{:xlyp_xc}, ::Type{BigFloat}) = (; c1 = big"0.722", c2 = big"0.347")

@inline function _math_construct(::Val{:xlyp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; c1, c2) = _q
    return MathMix(XC(((1 - c1 - c2, _math_semilocal(lda_x(_T))), (c1, _math_semilocal(b88_x(_T))), (c2, _math_semilocal(_math_build(Val(:pw91_x), _T, _P))), (convert(_R, 1), _math_semilocal(lyp_c(_T))))), (), nothing)
end
