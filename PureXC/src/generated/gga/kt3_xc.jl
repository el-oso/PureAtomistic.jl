# Written by gen/convert.jl from math/gga/kt3_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:kt3_xc}) = Val(:kt3_xc)
_math_external(::Val{:kt3_xc}) = ()
_math_defaults(::Val{:kt3_xc}, ::Type{Float64}) = (; alpha = 1.092, beta = 0.864409, epsilon = 0.925452, o1 = 1.05151, o2 = 1.43169)
_math_defaults(::Val{:kt3_xc}, ::Type{Float32}) = (; alpha = 1.092f0, beta = 0.864409f0, epsilon = 0.925452f0, o1 = 1.05151f0, o2 = 1.43169f0)
_math_defaults(::Val{:kt3_xc}, ::Type{BigFloat}) = (; alpha = big"1.092", beta = big"0.864409", epsilon = big"0.925452", o1 = big"1.05151", o2 = big"1.43169")
_math_constants(::Val{:kt3_xc}, ::Type{Float64}) = (; _c1 = 0.1, _c2 = -0.004)
_math_constants(::Val{:kt3_xc}, ::Type{Float32}) = (; _c1 = 0.1f0, _c2 = -0.004f0)
_math_constants(::Val{:kt3_xc}, ::Type{BigFloat}) = (; _c1 = big"0.1", _c2 = big"-0.004")

@inline function _math_construct(::Val{:kt3_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2) = _math_constants(Val(:kt3_xc), _R)
    (; alpha, beta, epsilon, o1, o2) = _q
    return MathMix(XC(((alpha - 1 - epsilon * o1 / o2, _math_semilocal(lda_x(_T))), (epsilon / o2, _math_semilocal(_math_build(Val(:optx_x), _T, _P))), (beta, _math_semilocal(lyp_c(_T))), (convert(_R, 1), _math_semilocal(_math_build(Val(:kt1_x), _T, _P, (; delta = _c1, gamma = _c2)))))), (), nothing)
end
