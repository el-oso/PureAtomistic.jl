# Written by gen/convert.jl from math/mgga/jk_x.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:jk_x}) = Val(:jk_x)
_math_external(::Val{:jk_x}) = ()
_math_defaults(::Val{:jk_x}, ::Type{Float64}) = (; beta = 0.0586, gamma = 6.0)
_math_defaults(::Val{:jk_x}, ::Type{Float32}) = (; beta = 0.0586f0, gamma = 6.0f0)
_math_defaults(::Val{:jk_x}, ::Type{BigFloat}) = (; beta = big"0.0586", gamma = big"6.0")
_math_constants(::Val{:jk_x}, ::Type{Float64}) = (; _c1 = -0.9305257363491001, cx = 0.9305257363491001)
_math_constants(::Val{:jk_x}, ::Type{Float32}) = (; _c1 = -0.9305257f0, cx = 0.9305257f0)
_math_constants(::Val{:jk_x}, ::Type{BigFloat}) = (; _c1 = big"-9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01", cx = big"9.305257363491000250020102180716672510261793002790024301484353348697203590900482e-01")

@inline function _math_construct(::Val{:jk_x}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; cx) = _math_constants(Val(:jk_x), _R)
    (; beta, gamma) = _q
    _q2 = gamma * beta
    _q1 = beta / cx
    return MathLaplacian{:jk_x, _T, _P}((; _q..., _q2, _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_channel(_f::MathLaplacian{:jk_x}, _s::MathChannel)
    _R = _math_type(_s.n)
    (; _c1) = _math_constants(Val(:jk_x), _R)
    (; _q1, _q2) = _f.params
    lapl_s = _s.lapl
    n_s = _s.n
    sigma_s = _s.sigma
    _v1 = sigma_s * _math_rpow(n_s, Val(-8), Val(3))
    _v3 = _math_through(@inline((_u2) -> (_u2^2, _u2 * _b88_h(_u2))), _v1)
    _v4 = _v3[1]
    _v5 = _v3[2]
    _v6 = _q1 * fast_div(_v4, (1 + _q2 * _v5) * (3 * _v1 - 2 * (lapl_s * _math_rpow(n_s, Val(-5), Val(3)))))
    return (; energy = _c1 * (_math_rpow(n_s, Val(4), Val(3)) * (1 + _v6)))
end

_math_shape(::MathLaplacian{:jk_x}) = _ChannelSum()
kind(::MathLaplacian{:jk_x}) = :exchange

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:jk_x}) = Val(false)
