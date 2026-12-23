# Written by gen/convert.jl from math/hyb/lb07_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lb07_xc}) = Val(:lb07_xc)
_math_external(::Val{:lb07_xc}) = (:w, :omega)
_math_defaults(::Val{:lb07_xc}, ::Type{Float64}) = (; omega = 0.5, w = 0.9)
_math_defaults(::Val{:lb07_xc}, ::Type{Float32}) = (; omega = 0.5f0, w = 0.9f0)
_math_defaults(::Val{:lb07_xc}, ::Type{BigFloat}) = (; omega = big"0.5", w = big"0.9")

@inline function _math_construct(::Val{:lb07_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega, w) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(lyp_c(_T))), (w, _math_semilocal(_math_build(Val(:erf_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(1, -1, omega),), nothing)
end
