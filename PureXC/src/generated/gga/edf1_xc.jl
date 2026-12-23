# Written by gen/convert.jl from math/gga/edf1_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:edf1_xc}) = Val(:edf1_xc)
_math_external(::Val{:edf1_xc}) = ()
_math_defaults(::Val{:edf1_xc}, ::Type{Float64}) = (; c1 = 10.4017, c2 = -8.44793, cx = 1.030952)
_math_defaults(::Val{:edf1_xc}, ::Type{Float32}) = (; c1 = 10.4017f0, c2 = -8.44793f0, cx = 1.030952f0)
_math_defaults(::Val{:edf1_xc}, ::Type{BigFloat}) = (; c1 = big"10.4017", c2 = big"-8.44793", cx = big"1.030952")
_math_constants(::Val{:edf1_xc}, ::Type{Float64}) = (; _c1 = 0.0035, _c2 = 0.055, _c3 = 0.158, _c4 = 0.25, _c5 = 0.3505)
_math_constants(::Val{:edf1_xc}, ::Type{Float32}) = (; _c1 = 0.0035f0, _c2 = 0.055f0, _c3 = 0.158f0, _c4 = 0.25f0, _c5 = 0.3505f0)
_math_constants(::Val{:edf1_xc}, ::Type{BigFloat}) = (; _c1 = big"0.0035", _c2 = big"0.055", _c3 = big"0.158", _c4 = big"0.25", _c5 = big"0.3505")

@inline function _math_construct(::Val{:edf1_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c2, _c3, _c4, _c5) = _math_constants(Val(:edf1_xc), _R)
    (; c1, c2, cx) = _q
    return MathMix(XC(((cx - c1 - c2, _math_semilocal(lda_x(_T))), (c2, _math_semilocal(b88_x(_T))), (c1, _math_semilocal(_math_build(Val(:b88_x), _T, _P, (; beta = _c1, gamma = convert(_R, 6))))), (convert(_R, 1), _math_semilocal(_math_build(Val(:lyp_c), _T, _P, (; a = _c2, b = _c3, c = _c4, d = _c5)))))), (), nothing)
end
