# The Boys function F_m(t) = ∫₀¹ u^{2m} e^{−t u²} du, after Helgaker, Jørgensen & Olsen,
# Molecular Electronic-Structure Theory (2000), §9.8.

"""
    BOYS_T_LARGE = 36

The argument at which [`boys!`](@ref) switches from the tabulated Taylor expansion to `F_0(t) =
½√(π/t)` and upward recurrence. At `t = 36` the relative error of `½√(π/t)` is `erfc(6) ≈ 2e-17`.
"""
const BOYS_T_LARGE = 36

"""
    BOYS_M_MAX = 22

The largest order [`boys!`](@ref) evaluates. The table holds orders up to `BOYS_M_MAX + 7`, which
the 8-term Taylor sum at order `BOYS_M_MAX` reads.
"""
const BOYS_M_MAX = 22

"""
    boys!(F::AbstractVector{T}, nmax::Int, t::T) where {T<:Union{Float32,Float64}} -> F

Write the Boys function values `F_m(t) = ∫₀¹ u^{2m} e^{−t u²} du` for `m = 0:nmax` into
`F[begin + m]`, and return `F`. `F` may be longer than `nmax + 1`; its other entries are not
touched.

For `t < BOYS_T_LARGE`, `F_nmax` is the 8-term Taylor sum `Σ_{k=0}^{7} (−δ)^k/k! · F_{nmax+k}(t₀)`
about the nearest table node `t₀ = i/16` (`δ = t − t₀` is exact in binary), and the lower orders
follow by the downward recurrence `F_m = (2t F_{m+1} + e^{−t})/(2m + 1)`. For `t ≥ BOYS_T_LARGE`,
`F_0 = ½√(π/t)` and the higher orders follow by the upward recurrence
`F_m = ((2m − 1) F_{m−1} − e^{−t})/(2t)`, which is neutrally stable for `t > m`. Both recurrences
lose at most about 1 ulp per step. A Float32 `t` is evaluated in Float64 and each value is rounded
to Float32 once.

Throws an `ArgumentError` for `nmax` outside `0:BOYS_M_MAX` and for a `t` that is negative or not
finite, and a `DimensionMismatch` when `F` is shorter than `nmax + 1`. Other number types throw an
`ArgumentError`: the table has Float64 accuracy.
"""
function boys!(F::AbstractVector{T}, nmax::Int, t::T) where {T <: Union{Float32, Float64}}
    _check_boys(nmax, t)
    length(F) >= nmax + 1 || throw(
        DimensionMismatch(@msg("integrals: Boys scratch has length $(length(F)), order $(nmax) needs $(nmax + 1)"))
    )
    x = Float64(t)
    if x < BOYS_T_LARGE
        f = _boys_taylor(nmax, x)
        F[begin + nmax] = T(f)
        e = nmax > 0 ? exp(-x) : zero(x)
        for m in (nmax - 1):-1:0
            f = (2x * f + e) / (2m + 1)
            F[begin + m] = T(f)
        end
    else
        f = _boys_large_f0(x)
        F[begin] = T(f)
        e = nmax > 0 ? exp(-x) : zero(x)
        for m in 1:nmax
            f = ((2m - 1) * f - e) / (2x)
            F[begin + m] = T(f)
        end
    end
    return F
end

"""
    boys(m::Int, t::T) where {T<:Union{Float32,Float64}} -> T

The Boys function `F_m(t)`, equal to `boys!(F, m, t)[begin + m]`: the Taylor sum at order `m` for
`t < BOYS_T_LARGE`, the upward recurrence from `F_0` otherwise. Throws as [`boys!`](@ref) does.
"""
function boys(m::Int, t::T) where {T <: Union{Float32, Float64}}
    _check_boys(m, t)
    x = Float64(t)
    x < BOYS_T_LARGE && return T(_boys_taylor(m, x))
    f = _boys_large_f0(x)
    e = exp(-x)
    for k in 1:m
        f = ((2k - 1) * f - e) / (2x)
    end
    return T(f)
end

boys!(F::AbstractVector, nmax::Int, t::Real) = _boys_type_error()
boys(m::Int, t::Real) = _boys_type_error()

_boys_type_error() =
    throw(ArgumentError("integrals: boys! supports Float32 and Float64; the table has Float64 accuracy"))

function _check_boys(nmax::Int, t::Union{Float32, Float64})
    nmax >= 0 || throw(ArgumentError(@msg("integrals: Boys order $(nmax) is negative")))
    nmax <= BOYS_M_MAX ||
        throw(ArgumentError(@msg("integrals: Boys order $(nmax) is above BOYS_M_MAX = $(BOYS_M_MAX)")))
    (isfinite(t) && t >= 0) ||
        throw(ArgumentError(@msg("integrals: Boys argument must be finite and ≥ 0, got $(Float64(t))")))
    return nothing
end

# BOYS_TABLE as a matrix, `_BOYS_COLUMNS[m + 1, i + 1] = F_m(i/16)`, so that the orders of one node
# are a contiguous column.
const _BOYS_COLUMNS = [BOYS_TABLE[i][m] for m in eachindex(BOYS_TABLE[1]), i in eachindex(BOYS_TABLE)]

# F_n(x) for 0 ≤ x < BOYS_T_LARGE and 0 ≤ n ≤ BOYS_M_MAX: the Taylor sum about the nearest node
# i/16, by Horner's rule in −δ, with δ/(k + 1) as δ times the rounded 1/(k + 1). 16x and i/16 are
# exact, and so is δ = x − i/16 (Sterbenz).
function _boys_taylor(n::Int, x::Float64)
    i = round(Int, 16x)
    δ = x - i / 16
    c = view(_BOYS_COLUMNS, (n + 1):(n + 8), i + 1)
    f = c[8]
    f = c[7] - (δ * (1 / 7)) * f
    f = c[6] - (δ * (1 / 6)) * f
    f = c[5] - (δ * (1 / 5)) * f
    f = c[4] - (δ * (1 / 4)) * f
    f = c[3] - (δ * (1 / 3)) * f
    f = c[2] - (δ * (1 / 2)) * f
    f = c[1] - δ * f
    return f
end

_boys_large_f0(x::Float64) = sqrt(π / x) / 2
