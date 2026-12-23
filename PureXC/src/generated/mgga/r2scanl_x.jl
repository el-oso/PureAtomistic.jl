# Written by gen/convert.jl from math/mgga/r2scanl_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:r2scanl_x}) = Val(:r2scanl_x)
_math_density(::Val{:r2scanl_x}) = 1.0e-11
_math_external(::Val{:r2scanl_x}) = ()
_math_defaults(::Val{:r2scanl_x}, ::Type{Float64}) = (;)
_math_defaults(::Val{:r2scanl_x}, ::Type{Float32}) = (;)
_math_defaults(::Val{:r2scanl_x}, ::Type{BigFloat}) = (;)
_math_constants(::Val{:r2scanl_x}, ::Type{Float64}) = (; _r1_4 = 0.25, _r1_2 = 0.5)
_math_constants(::Val{:r2scanl_x}, ::Type{Float32}) = (; _r1_4 = 0.25f0, _r1_2 = 0.5f0)
_math_constants(::Val{:r2scanl_x}, ::Type{BigFloat}) = (; _r1_4 = big"2.5e-01", _r1_2 = big"5e-01")

@inline function _math_construct(::Val{:r2scanl_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    return MathLaplacian{:r2scanl_x, _T, _P}(_q, (; pc07_opt_k = _math_build(Val(:pc07_opt_k), _P, _P), orbital = _math_build(Val(:r2scan_x), _P, _P)), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:r2scanl_x}, _s::MathChannel)
    _c = _f.components
    return (; energy = nothing, pc07_opt_k = _component_channel(_c.pc07_opt_k, _s))
end

@inline function _math_total(_f::MathLaplacian{:r2scanl_x}, _p::MathPoint, _a, _b)
    _c = _f.components
    n = _p.n
    n_a = _p.a.n
    n_b = _p.b.n
    pc07_opt_k_a = _a.pc07_opt_k
    pc07_opt_k_b = _b.pc07_opt_k
    sigma_a = _p.a.sigma
    sigma_ab = _p.sigma_ab
    sigma_b = _p.b.sigma
    return n * _component_per_particle(_c.orbital, _math_replaced(_p, n_a, n_b, sigma_a, sigma_ab, sigma_b, nothing, nothing, pc07_opt_k_a, pc07_opt_k_b))
end

@inline function _math_total(_f::MathLaplacian{:r2scanl_x}, _p::_MathRestricted, _a, _b)
    _c = _f.components
    _R = _math_type(_p.n)
    (; _r1_2, _r1_4) = _math_constants(Val(:r2scanl_x), _R)
    n = _p.n
    pc07_opt_k_a = _a.pc07_opt_k
    sigma = _p.sigma
    _v1 = _r1_4 * sigma
    return n * _component_per_particle(_c.orbital, _math_replaced(_p, _r1_2 * n, _v1, _v1, nothing, pc07_opt_k_a))
end

_math_shape(::MathLaplacian{:r2scanl_x}) = _ChannelsAndTotal()
kind(::MathLaplacian{:r2scanl_x}) = :exchange

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:r2scanl_x}) = Val(false)
