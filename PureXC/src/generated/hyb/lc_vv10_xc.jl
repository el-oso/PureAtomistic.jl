# Written by gen/convert.jl from math/hyb/lc_vv10_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lc_vv10_xc}) = Val(:lc_vv10_xc)
_math_density(::Val{:lc_vv10_xc}) = 1.0e-12
_math_external(::Val{:lc_vv10_xc}) = (:b, :C, :a_far, :a_near, :omega)
_math_defaults(::Val{:lc_vv10_xc}, ::Type{Float64}) = (; C = 0.0089, a_far = 1.0, a_near = -1.0, b = 6.3, omega = 0.45)
_math_defaults(::Val{:lc_vv10_xc}, ::Type{Float32}) = (; C = 0.0089f0, a_far = 1.0f0, a_near = -1.0f0, b = 6.3f0, omega = 0.45f0)
_math_defaults(::Val{:lc_vv10_xc}, ::Type{BigFloat}) = (; C = big"0.0089", a_far = big"1.0", a_near = big"-1.0", b = big"6.3", omega = big"0.45")

@inline function _math_construct(::Val{:lc_vv10_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; C, a_far, a_near, b, omega) = _q
    return MathMix(XC(((convert(_R, 1), _math_semilocal(pbe_c(_T))), (-a_near, _math_semilocal(_math_build(Val(:hjs_pbe_x), _T, _P, (; omega = omega)))))), (AttenuatedExchange{:erf, _T}(a_far, a_near, omega),), VV10Correlation{_T}(b, C, 1.0e-15))
end
