# Written by gen/convert.jl from math/gga/pbe1w_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:pbe1w_xc}) = Val(:pbe1w_xc)
_math_external(::Val{:pbe1w_xc}) = ()
_math_defaults(::Val{:pbe1w_xc}, ::Type{Float64}) = (; w = 0.74)
_math_defaults(::Val{:pbe1w_xc}, ::Type{Float32}) = (; w = 0.74f0)
_math_defaults(::Val{:pbe1w_xc}, ::Type{BigFloat}) = (; w = big"0.74")

@inline function _math_construct(::Val{:pbe1w_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; w) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_x(_T))), (w, _math_semilocal(pbe_c(_T))), (1 - w, _math_semilocal(lda_c_vwn(_T))))), (), nothing)
end
