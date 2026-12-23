# Written by gen/convert.jl from math/mgga/cc06_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:cc06_xc}) = Val(:cc06_xc)
_math_external(::Val{:cc06_xc}) = ()
_math_defaults(::Val{:cc06_xc}, ::Type{Float64}) = (; alpha = -0.0007, beta = 0.008, gamma = 0.026)
_math_defaults(::Val{:cc06_xc}, ::Type{Float32}) = (; alpha = -0.0007f0, beta = 0.008f0, gamma = 0.026f0)
_math_defaults(::Val{:cc06_xc}, ::Type{BigFloat}) = (; alpha = big"-0.0007", beta = big"0.0080", gamma = big"0.026")
_math_constants(::Val{:cc06_xc}, ::Type{Float64}) = (; _c1 = 0.38483473155912656)
_math_constants(::Val{:cc06_xc}, ::Type{Float32}) = (; _c1 = 0.38483474f0)
_math_constants(::Val{:cc06_xc}, ::Type{BigFloat}) = (; _c1 = big"3.848347315591265829009327763367651103887188962429795909707867343141382089439326e-01")

@inline function _math_construct(::Val{:cc06_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _c1) = _math_constants(Val(:cc06_xc), _R)
    (; beta, gamma) = _q
    _q1 = _c1 * beta
    _q2 = _c1 * gamma
    return MathLaplacian{:cc06_xc, _T, _P}((; _q..., _q1, _q2), (; slater_x = lda_x(_P), lda_c_pw = lda_c_pw(_P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:cc06_xc}, _p::MathPoint, _a, _b)
    _c = _f.components
    (; _q1, _q2, alpha) = _f.params
    lapl = _p.lapl
    n = _p.n
    _L_ = fast_div(_math_rpow(n, Val(-2), Val(3)) * lapl, n)
    _v1 = (_component_per_particle(_c.slater_x, _p) + _component_per_particle(_c.lda_c_pw, _p)) * (1 + fast_div(alpha + _q1 * _L_, 1 + _q2 * _L_))
    return n * _v1
end

@inline function _math_total(_f::MathLaplacian{:cc06_xc}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    (; _q1, _q2, alpha) = _f.params
    lapl = _p.lapl
    n = _p.n
    _L_ = fast_div(_math_rpow(n, Val(-2), Val(3)) * lapl, n)
    _v1 = (_component_per_particle(_c.slater_x, _p) + _component_per_particle(_c.lda_c_pw, _p)) * (1 + fast_div(alpha + _q1 * _L_, 1 + _q2 * _L_))
    return n * _v1
end

_math_shape(::MathLaplacian{:cc06_xc}) = _JointTotal()
kind(::MathLaplacian{:cc06_xc}) = :exchange_correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:cc06_xc}) = Val(false)
