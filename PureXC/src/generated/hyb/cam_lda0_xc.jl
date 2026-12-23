# Written by gen/convert.jl from math/hyb/cam_lda0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cam_lda0_xc}) = Val(:cam_lda0_xc)
_math_external(::Val{:cam_lda0_xc}) = ()
_math_defaults(::Val{:cam_lda0_xc}, ::Type{Float64}) = (; long_fraction = 0.5, omega = 0.3333333333333333, short_fraction = 0.25)
_math_defaults(::Val{:cam_lda0_xc}, ::Type{Float32}) = (; long_fraction = 0.5f0, omega = 0.33333334f0, short_fraction = 0.25f0)
_math_defaults(::Val{:cam_lda0_xc}, ::Type{BigFloat}) = (; long_fraction = big"5e-01", omega = big"3.333333333333333333333333333333333333333333333333333333333333333333333333333348e-01", short_fraction = big"2.5e-01")

@inline function _math_construct(::Val{:cam_lda0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; long_fraction, omega, short_fraction) = _q
    return MathMix(XC(((1 - long_fraction, _math_semilocal(lda_x(_T))), (convert(_R, 1), _math_semilocal(lda_c_pw_mod(_T))), (long_fraction - short_fraction, _math_semilocal(_math_build(Val(:erf_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(long_fraction, short_fraction - long_fraction, omega),), nothing)
end
