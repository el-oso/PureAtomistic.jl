# Written by gen/convert.jl from math/hyb/apf_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:apf_xc}) = Val(:apf_xc)
_math_external(::Val{:apf_xc}) = ()
_math_defaults(::Val{:apf_xc}, ::Type{Float64}) = (; a_becke = 0.2, a_pbe = 0.25, ac = 0.81, ax = 0.72, f = 0.411)
_math_defaults(::Val{:apf_xc}, ::Type{Float32}) = (; a_becke = 0.2f0, a_pbe = 0.25f0, ac = 0.81f0, ax = 0.72f0, f = 0.411f0)
_math_defaults(::Val{:apf_xc}, ::Type{BigFloat}) = (; a_becke = big"0.20", a_pbe = big"0.25", ac = big"0.81", ax = big"0.72", f = big"0.411")

@inline function _math_construct(::Val{:apf_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a_becke, a_pbe, ac, ax, f) = _q
    return MathMix(XC(((f * (1 - a_becke - ax), _math_semilocal(lda_x(_T))), (f * ax, _math_semilocal(b88_x(_T))), (f * (1 - ac), _math_semilocal(lda_c_pw(_T))), (f * ac, _math_semilocal(_math_build(Val(:pw91_c), _T, _P))), ((1 - f) * (1 - a_pbe), _math_semilocal(pbe_x(_T))), (1 - f, _math_semilocal(pbe_c(_T))))), (AttenuatedExchange{:erf, _T}(f * a_becke + (1 - f) * a_pbe, 0, 0),), nothing)
end
