# Written by gen/convert.jl from math/mgga/zlp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zlp_xc}) = Val(:zlp_xc)
_math_external(::Val{:zlp_xc}) = ()
_math_defaults(::Val{:zlp_xc}, ::Type{Float64}) = (; c = 0.828432, d = 0.0215509, k = 0.002047107)
_math_defaults(::Val{:zlp_xc}, ::Type{Float32}) = (; c = 0.828432f0, d = 0.0215509f0, k = 0.002047107f0)
_math_defaults(::Val{:zlp_xc}, ::Type{BigFloat}) = (; c = big"0.828432", d = big"0.0215509", k = big"0.002047107")
_math_constants(::Val{:zlp_xc}, ::Type{Float64}) = (; _r1_8 = 0.125)
_math_constants(::Val{:zlp_xc}, ::Type{Float32}) = (; _r1_8 = 0.125f0)
_math_constants(::Val{:zlp_xc}, ::Type{BigFloat}) = (; _r1_8 = big"1.25e-01")

@inline function _math_construct(::Val{:zlp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    _R = _P
    (; _r1_8) = _math_constants(Val(:zlp_xc), _R)
    (; d, k) = _q
    _q2 = _r1_8 * d
    _q1 = 1 / k
    return MathLaplacian{:zlp_xc, _T, _P}((; _q..., _q2, _q1), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:zlp_xc}, _p::MathPoint, _a, _b)
    (; _q1, _q2, c, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local g = fast_cbrt(_u1)
                return (g, _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(-5), Val(3)), g * fast_log1p(_q1 * fast_invcbrt(_u1)))
            end
        ), n
    )
    g = _v2[1]
    _v3 = _v2[2]
    _v4 = _v2[3]
    _v5 = _v2[4]
    _w_ = sigma * _v3 - lapl * _v4
    _eps_ = (g * (c + _q2 * _w_)) * (1 - k * _v5)
    return -n * _eps_
end

@inline function _math_total(_f::MathLaplacian{:zlp_xc}, _p::_MathRestricted, _a, _b)
    (; _q1, _q2, c, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local g = fast_cbrt(_u1)
                return (g, _math_rpow(_u1, Val(-8), Val(3)), _math_rpow(_u1, Val(-5), Val(3)), g * fast_log1p(_q1 * fast_invcbrt(_u1)))
            end
        ), n
    )
    g = _v2[1]
    _v3 = _v2[2]
    _v4 = _v2[3]
    _v5 = _v2[4]
    _w_ = sigma * _v3 - lapl * _v4
    _eps_ = (g * (c + _q2 * _w_)) * (1 - k * _v5)
    return -n * _eps_
end

_math_shape(::MathLaplacian{:zlp_xc}) = _ReducedTotal()
kind(::MathLaplacian{:zlp_xc}) = :exchange_correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:zlp_xc}) = Val(false)
