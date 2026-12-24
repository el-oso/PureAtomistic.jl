# Written by gen/convert.jl from math/mgga/lp90_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:lp90_xc}) = Val(:lp90_xc)
_math_external(::Val{:lp90_xc}) = ()
_math_defaults(::Val{:lp90_xc}, ::Type{Float64}) = (; c0 = 0.80569, d0 = 0.0030124, k = 0.0040743)
_math_defaults(::Val{:lp90_xc}, ::Type{Float32}) = (; c0 = 0.80569f0, d0 = 0.0030124f0, k = 0.0040743f0)
_math_defaults(::Val{:lp90_xc}, ::Type{BigFloat}) = (; c0 = big"0.80569", d0 = big"0.0030124", k = big"0.0040743")
_math_constants(::Val{:lp90_xc}, ::Type{Float64}) = (; _r1_8 = 0.125)
_math_constants(::Val{:lp90_xc}, ::Type{Float32}) = (; _r1_8 = 0.125f0)
_math_constants(::Val{:lp90_xc}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01")

@inline function _math_construct(::Val{:lp90_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_8) = _math_constants(Val(:lp90_xc), _R)
    (; d0) = _q
    _q1 = _r1_8 * d0
    return MathLaplacian{:lp90_xc, _T, _P}((; _q..., _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:lp90_xc}, _p::MathPoint, _a, _b)
    (; _q1, c0, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _tw_ = fast_div(sigma, n) - lapl
    return -n * fast_div(c0 + _q1 * (_tw_ * _math_rpow(n, Val(-5), Val(3))), k + fast_invcbrt(n))
end

@inline function _math_total(_f::MathLaplacian{:lp90_xc}, _p::_MathRestricted, _a, _b)
    (; _q1, c0, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _tw_ = fast_div(sigma, n) - lapl
    return -n * fast_div(c0 + _q1 * (_tw_ * _math_rpow(n, Val(-5), Val(3))), k + fast_invcbrt(n))
end

_math_shape(::MathLaplacian{:lp90_xc}) = _ReducedTotal()
kind(::MathLaplacian{:lp90_xc}) = :exchange_correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:lp90_xc}) = Val(false)
