# Written by gen/convert.jl from math/mgga/zlp_xc.toml. Not to be edited: change the math file or its hints and
# run the converter.

_math_file(::Val{:zlp_xc}) = Val(:zlp_xc)
_math_external(::Val{:zlp_xc}) = ()
_math_defaults(::Val{:zlp_xc}, ::Type{Float64}) = (; c = 0.828432, d = 0.0215509, k = 0.002047107)
_math_defaults(::Val{:zlp_xc}, ::Type{Float32}) = (; c = 0.828432f0, d = 0.0215509f0, k = 0.002047107f0)
_math_defaults(::Val{:zlp_xc}, ::Type{BigFloat}) = (; c = big"0.828432", d = big"0.0215509", k = big"0.002047107")

@inline function _math_construct(::Val{:zlp_xc}, ::Type{_T}, ::Type{_P}, _q::NamedTuple, _d::Float64) where {_T, _P}
    (; d, k) = _q
    _q1 = 1 / k
    _q2 = d / 8
    return MathLaplacian{:zlp_xc, _T, _P}((; _q..., _q1, _q2), (;), _math_thresholds(_T, _d), _math_tau_default(_T))
end

@inline function _math_total(_f::MathLaplacian{:zlp_xc}, _p::MathPoint, _a, _b)
    (; _q1, _q2, c, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ci = fast_invcbrt(_u1)
                local whole = _math_rpow(_u1, Val(5), Val(3)) * (ci - k * fast_log1p(_q1 * ci))
                return (whole, whole * _math_rpow(_u1, Val(-8), Val(3)), whole * _math_rpow(_u1, Val(-5), Val(3)))
            end
        ), n
    )
    whole = _v2[1]
    _v3 = _v2[2]
    _v4 = _v2[3]
    return -c * whole - _q2 * (_v3 * sigma) + _q2 * (_v4 * lapl)
end

@inline function _math_total(_f::MathLaplacian{:zlp_xc}, _p::_MathRestricted, _a, _b)
    (; _q1, _q2, c, k) = _f.params
    lapl = _p.lapl
    n = _p.n
    sigma = _p.sigma
    _v2 = _math_through(
        @inline(
            function (_u1)
                local ci = fast_invcbrt(_u1)
                local whole = _math_rpow(_u1, Val(5), Val(3)) * (ci - k * fast_log1p(_q1 * ci))
                return (whole, whole * _math_rpow(_u1, Val(-8), Val(3)), whole * _math_rpow(_u1, Val(-5), Val(3)))
            end
        ), n
    )
    whole = _v2[1]
    _v3 = _v2[2]
    _v4 = _v2[3]
    return -c * whole - _q2 * (_v3 * sigma) + _q2 * (_v4 * lapl)
end

_math_shape(::MathLaplacian{:zlp_xc}) = _ReducedTotal()
kind(::MathLaplacian{:zlp_xc}) = :exchange_correlation

# The formula takes the Laplacian and no τ: the τ of the caller is ignored completely, σ is not bounded by 8nτ.
_math_uses_tau(::MathLaplacian{:zlp_xc}) = Val(false)
