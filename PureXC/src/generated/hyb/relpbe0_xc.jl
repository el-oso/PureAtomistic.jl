# Written by gen/convert.jl from math/hyb/relpbe0_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:relpbe0_xc}) = Val(:relpbe0_xc)
_math_external(::Val{:relpbe0_xc}) = (:a0, :c_gga, :c_lda, :kappa, :beta, :mu)
_math_defaults(::Val{:relpbe0_xc}, ::Type{Float64}) = (; a0 = 0.2311865490779869, beta = 0.06791249476107648, c_gga = 0.39051822098129085, c_lda = 0.6094817790187091, kappa = 1.009008835630956, mu = 0.04102242166916949)
_math_defaults(::Val{:relpbe0_xc}, ::Type{Float32}) = (; a0 = 0.23118655f0, beta = 0.0679125f0, c_gga = 0.39051822f0, c_lda = 0.60948175f0, kappa = 1.0090089f0, mu = 0.04102242f0)
_math_defaults(::Val{:relpbe0_xc}, ::Type{BigFloat}) = (; a0 = big"0.2311865490779869", beta = big"0.06791249476107648", c_gga = big"0.39051822098129085", c_lda = big"0.6094817790187091", kappa = big"1.009008835630956", mu = big"0.04102242166916949")

@inline function _math_construct(::Val{:relpbe0_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; a0, beta, c_gga, c_lda, kappa, mu) = _q
    return MathMix(XC(((c_lda - c_gga, _math_semilocal(lda_c_pw_mod(_T))), (c_gga, _math_semilocal(_math_build(Val(:pbe_c), _T, _P, (; beta = beta)))), (1 - a0, _math_semilocal(_math_build(Val(:pbe_x), _T, _P, (; kappa = kappa, mu = mu)))))), (AttenuatedExchange{:erf, _T}(a0, 0, 0),), nothing)
end
