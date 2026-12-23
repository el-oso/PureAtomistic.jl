# Written by gen/convert.jl from math/hyb/hyb_pbe_erf_gws_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:hyb_pbe_erf_gws_x}) = Val(:hyb_pbe_erf_gws_x)
_math_external(::Val{:hyb_pbe_erf_gws_x}) = (:omega,)
_math_defaults(::Val{:hyb_pbe_erf_gws_x}, ::Type{Float64}) = (; omega = 0.5)
_math_defaults(::Val{:hyb_pbe_erf_gws_x}, ::Type{Float32}) = (; omega = 0.5f0)
_math_defaults(::Val{:hyb_pbe_erf_gws_x}, ::Type{BigFloat}) = (; omega = big"0.5")

@inline function _math_construct(::Val{:hyb_pbe_erf_gws_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(_math_build(Val(:pbe_erf_gws_x), _T, _P, (; omega = omega)))),)), (AttenuatedExchange{:erf, _T}(1, -1, omega),), nothing)
end
