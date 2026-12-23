# Written by gen/convert.jl from math/mgga/otpss_d_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:otpss_d_xc}) = Val(:otpss_d_xc)
_math_external(::Val{:otpss_d_xc}) = ()
_math_defaults(::Val{:otpss_d_xc}, ::Type{Float64}) = (;)
_math_defaults(::Val{:otpss_d_xc}, ::Type{Float32}) = (;)
_math_defaults(::Val{:otpss_d_xc}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:otpss_d_xc}, ::Type{Float64}) = (; _c1 = 0.08861, _c2 = 0.59, _c3 = 0.9269, _c4 = 0.6225, _c5 = 2.154, _c6 = 0.7, _c7 = 3.43, _c8 = 0.75896, _c9 = 0.165, _c10 = 0.778, _c11 = 0.41567)
_math_constants(::Val{:otpss_d_xc}, ::Type{Float32}) = (; _c1 = 0.08861f0, _c2 = 0.59f0, _c3 = 0.9269f0, _c4 = 0.6225f0, _c5 = 2.154f0, _c6 = 0.7f0, _c7 = 3.43f0, _c8 = 0.75896f0, _c9 = 0.165f0, _c10 = 0.778f0, _c11 = 0.41567f0)
_math_constants(::Val{:otpss_d_xc}, ::Type{BigFloat}) = (; _c1 = big"0.08861", _c2 = big"0.59", _c3 = big"0.9269", _c4 = big"0.6225", _c5 = big"2.1540", _c6 = big"0.7", _c7 = big"3.43", _c8 = big"0.75896", _c9 = big"0.165", _c10 = big"0.778", _c11 = big"0.41567")

@inline function _math_construct(::Val{:otpss_d_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1, _c10, _c11, _c2, _c3, _c4, _c5, _c6, _c7, _c8, _c9) = _math_constants(Val(:otpss_d_xc), _R)
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:tpss_c), _T, _P, (; beta = _c1, c0 = _c2, c1 = _c3, c2 = _c4, c3 = _c5, d = _c6)))), (convert(_R, 1), _math_semilocal(_math_build(Val(:tpss_x), _T, _P, (; b = _c7, c = _c8, e = _c9, kappa = _c10, mu = _c11)))))), (), nothing)
end
