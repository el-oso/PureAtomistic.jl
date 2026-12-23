# Written by gen/convert.jl from math/hyb/edf2_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:edf2_xc}) = Val(:edf2_xc)
_math_external(::Val{:edf2_xc}) = ()
_math_defaults(::Val{:edf2_xc}, ::Type{Float64}) = (; a0 = 0.1695)
_math_defaults(::Val{:edf2_xc}, ::Type{Float32}) = (; a0 = 0.1695f0)
_math_defaults(::Val{:edf2_xc}, ::Type{BigFloat}) = (; a0 = big"0.1695")
_math_constants(::Val{:edf2_xc}, ::Type{Float64}) = (; _c1 = 0.2811, _c2 = 0.6227, _c3 = 0.3029, _c4 = 0.5998, _c5 = -0.0551, _c6 = 0.0035, _c7 = -0.0053, _c8 = 0.055, _c9 = 0.158, _c10 = 0.25, _c11 = 0.3505)
_math_constants(::Val{:edf2_xc}, ::Type{Float32}) = (; _c1 = 0.2811f0, _c2 = 0.6227f0, _c3 = 0.3029f0, _c4 = 0.5998f0, _c5 = -0.0551f0, _c6 = 0.0035f0, _c7 = -0.0053f0, _c8 = 0.055f0, _c9 = 0.158f0, _c10 = 0.25f0, _c11 = 0.3505f0)
_math_constants(::Val{:edf2_xc}, ::Type{BigFloat}) = (; _c1 = big"0.2811", _c2 = big"0.6227", _c3 = big"0.3029", _c4 = big"0.5998", _c5 = big"-0.0551", _c6 = big"0.0035", _c7 = big"-0.0053", _c8 = big"0.055", _c9 = big"0.158", _c10 = big"0.25", _c11 = big"0.3505")

@inline function _math_construct(::Val{:edf2_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c10, _c11, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9) = _math_constants(Val(:edf2_xc), _R)
    (; a0) = _q
    return MathMix(XC(((_c1, _math_semilocal(lda_x(_T))), (_c2, _math_semilocal(b88_x(_T))), (_c3, _math_semilocal(lda_c_vwn(_T))), (_c4, _math_semilocal(lyp_c(_T))), (_c5, _math_semilocal(_math_build(Val(:b88_x), _T, _P, (; beta = _c6, gamma = convert(_R, 6))))), (_c7, _math_semilocal(_math_build(Val(:lyp_c), _T, _P, (; a = _c8, b = _c9, c = _c10, d = _c11)))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
