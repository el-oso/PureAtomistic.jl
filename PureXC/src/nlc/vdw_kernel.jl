# The vdW-DF kernel φ(d, d′) of Dion et al., Phys. Rev. Lett. 92, 246401 (2004), Eqs. (14)-(16), from a
# committed table of biquintic Hermite cells (`data/vdw_kernel_table.bin`, written by
# `test/scans/vdw_kernel_hermite.jl`). Three regions, with S = d + d′, d = max, d′ = min:
#
# - small (S < smax): φ = G(S, w) − (2/π) ln S with w = ((d − d′)/S)². φ diverges logarithmically as
#   both arguments go to zero; G is analytic in S and w, and is tabulated on a uniform (S, w) grid.
# - large (S ≥ smax, d′ < dasym): ψ = φ R, R = d²(d² + d′²)(1 + d′²), on a uniform grid in x = ln d and
#   y = ln(1 + d′). Above d = exp(x1), ψ is tabulated in u = 1/d², in which it is smooth up to d = ∞.
# - asymptote (d′ ≥ dasym): φ = −C/(d² d′² (d² + d′²)), C = 12 (4π/9)³ (Dion Eq. 17), whose relative
#   error is below 1e-11 there.
#
# Every grid node holds the function and its partial derivatives up to second order in each variable (nine
# numbers), so the interpolant is C² across cells. The two arguments enter through their sum and the
# square of their difference, and through their order, so the value is exactly symmetric.

"""
    VdWKernelTable

The Hermite grids of the vdW-DF kernel; see [`vdw_kernel`](@ref). Each grid is a vector of nodes of nine
numbers `∂ᵃ_s ∂ᵇ_t f` for a, b = 0, 1, 2 in grid units, with `a` varying fastest.
"""
struct VdWKernelTable
    ns::Int
    nw::Int
    smax::Float64
    x0::Float64
    x1::Float64
    nx::Int
    ny::Int
    nu::Int
    nyc::Int
    dasym::Float64
    small::Vector{Float64}
    large::Vector{Float64}
    cont::Vector{Float64}
end

const _VDW_C = 12 * (4 * π / 9)^3
const _VDW_TABLE_MAGIC = 20261217.0
const _VDW_HEADER_WORDS = 11

# The grid of `n1 × n2` cells at word `first` of `words`, with its length checked against `n`.
function _vdw_grid(words::AbstractVector{Float64}, first::Int, n1::Int, n2::Int)
    count = 9 * (n1 + 1) * (n2 + 1)
    first + count - 1 <= length(words) || error("vdW kernel table: truncated data")
    return words[first:(first + count - 1)]
end

function _read_vdw_kernel_table(path::AbstractString)
    words = ltoh.(reinterpret(Float64, read(path)))
    length(words) >= _VDW_HEADER_WORDS && words[1] == _VDW_TABLE_MAGIC || error("vdW kernel table: expected the table header")
    ns, nw = Int(words[2]), Int(words[3])
    nx, ny, nu, nyc = Int(words[7]), Int(words[8]), Int(words[9]), Int(words[10])
    small = _vdw_grid(words, _VDW_HEADER_WORDS + 1, ns, nw)
    large = _vdw_grid(words, _VDW_HEADER_WORDS + 1 + length(small), nx, ny)
    cont = _vdw_grid(words, _VDW_HEADER_WORDS + 1 + length(small) + length(large), nu, nyc)
    _VDW_HEADER_WORDS + length(small) + length(large) + length(cont) == length(words) || error("vdW kernel table: trailing data")
    return VdWKernelTable(ns, nw, words[4], words[5], words[6], nx, ny, nu, nyc, words[11], small, large, cont)
end

include_dependency("data/vdw_kernel_table.bin")
const VDW_KERNEL_TABLE = _read_vdw_kernel_table(joinpath(@__DIR__, "data", "vdw_kernel_table.bin"))

# The quintic Hermite basis on [0, 1]: the functions that carry (f, f′, f″) at 0 and then at 1, and
# their first derivatives.
@inline function _quintic_basis(t::T) where {T}
    t2 = t * t
    t3 = t2 * t
    t4 = t3 * t
    t5 = t4 * t
    h = (
        1 - 10 * t3 + 15 * t4 - 6 * t5, t - 6 * t3 + 8 * t4 - 3 * t5, (t2 - 3 * t3 + 3 * t4 - t5) / 2,
        10 * t3 - 15 * t4 + 6 * t5, -4 * t3 + 7 * t4 - 3 * t5, (t3 - 2 * t4 + t5) / 2,
    )
    d = (
        -30 * t2 + 60 * t3 - 30 * t4, 1 - 18 * t2 + 32 * t3 - 15 * t4, (2 * t - 9 * t2 + 12 * t3 - 5 * t4) / 2,
        30 * t2 - 60 * t3 + 30 * t4, -12 * t2 + 28 * t3 - 15 * t4, (3 * t2 - 8 * t3 + 5 * t4) / 2,
    )
    return h, d
end

# The `s`-interpolation of the three numbers of `t`-order `q` at the nodes `l` and `r` (word offsets).
@inline function _quintic_row(data::Vector{Float64}, l::Int, r::Int, q::Int, H::NTuple{6, T}) where {T}
    a = l + 3q
    b = r + 3q
    return T(data[a]) * H[1] + T(data[a + 1]) * H[2] + T(data[a + 2]) * H[3] + T(data[b]) * H[4] + T(data[b + 1]) * H[5] + T(data[b + 2]) * H[6]
end

@inline function _quintic_column(g::NTuple{3, T}, h::NTuple{3, T}, H::NTuple{6, T}) where {T}
    return g[1] * H[1] + g[2] * H[2] + g[3] * H[3] + h[1] * H[4] + h[2] * H[5] + h[3] * H[6]
end

# Value and partials with respect to `s` and `t`, in grid units, of the biquintic Hermite interpolant of
# the grid `data` of `n1 × n2` cells at the grid coordinates (`s`, `t`); coordinates outside the grid use
# the nearest cell.
@inline function _quintic(data::Vector{Float64}, n1::Int, n2::Int, s::T, t::T) where {T <: Real}
    i = clamp(floor(Int, s), 0, n1 - 1)
    j = clamp(floor(Int, t), 0, n2 - 1)
    HU, dHU = _quintic_basis(s - i)
    HV, dHV = _quintic_basis(t - j)
    o0 = 9 * (i + (n1 + 1) * j) + 1
    o1 = o0 + 9 * (n1 + 1)
    g0 = (_quintic_row(data, o0, o0 + 9, 0, HU), _quintic_row(data, o0, o0 + 9, 1, HU), _quintic_row(data, o0, o0 + 9, 2, HU))
    g1 = (_quintic_row(data, o1, o1 + 9, 0, HU), _quintic_row(data, o1, o1 + 9, 1, HU), _quintic_row(data, o1, o1 + 9, 2, HU))
    e0 = (_quintic_row(data, o0, o0 + 9, 0, dHU), _quintic_row(data, o0, o0 + 9, 1, dHU), _quintic_row(data, o0, o0 + 9, 2, dHU))
    e1 = (_quintic_row(data, o1, o1 + 9, 0, dHU), _quintic_row(data, o1, o1 + 9, 1, dHU), _quintic_row(data, o1, o1 + 9, 2, dHU))
    return _quintic_column(g0, g1, HV), _quintic_column(e0, e1, HV), _quintic_column(g0, g1, dHV)
end

@noinline _throw_vdw_origin() = throw(DomainError(0, "vdW-DF kernel: both arguments are zero, where it diverges"))

"""
    vdw_kernel(tab, d1, d2) -> (phi, dphi_dd1)

The vdW-DF kernel and its partial derivative with respect to `d1`, for `d1, d2 ≥ 0` not both zero.
The kernel is exactly symmetric: `vdw_kernel(tab, a, b).phi === vdw_kernel(tab, b, a).phi`.
"""
function vdw_kernel(tab::VdWKernelTable, d1::T, d2::T) where {T <: Real}
    S = d1 + d2
    S > zero(T) || _throw_vdw_origin()
    r = (d1 - d2) / S
    if S < tab.smax
        w = r * r
        G, Gs, Gw = _quintic(tab.small, tab.ns, tab.nw, S * T(tab.ns / tab.smax), w * T(tab.nw))
        dG_dS = Gs * T(tab.ns / tab.smax)
        dG_dw = Gw * T(tab.nw)
        two_over_pi = 2 / T(π)
        return (; phi = G - two_over_pi * log(S), dphi_dd1 = dG_dS + dG_dw * 4 * r * d2 / (S * S) - two_over_pi / S)
    end
    hi = max(d1, d2)
    lo = min(d1, d2)
    if lo >= T(tab.dasym)
        h2 = hi * hi
        l2 = lo * lo
        phi = -T(_VDW_C) / (h2 * l2 * (h2 + l2))
        dh, dl = _asymptote_partials(hi, lo, phi)
        return (; phi, dphi_dd1 = d1 >= d2 ? dh : dl)
    end
    phi, dh, dl = _large_region(tab, hi, lo)
    return (; phi, dphi_dd1 = d1 >= d2 ? dh : dl)
end

# ∂φ/∂hi and ∂φ/∂lo of φ = −C/(hi² lo² (hi² + lo²)).
@inline function _asymptote_partials(hi::T, lo::T, phi::T) where {T}
    h2 = hi * hi
    l2 = lo * lo
    s2 = h2 + l2
    return -phi * (2 / hi + 2 * hi / s2), -phi * (2 / lo + 2 * lo / s2)
end

# (φ, ∂φ/∂hi, ∂φ/∂lo) in the large region.
@inline function _large_region(tab::VdWKernelTable, hi::T, lo::T) where {T <: Real}
    x = log(hi)
    y = log1p(lo)
    ymax = log1p(T(tab.dasym))
    if x > T(tab.x1)
        umax = exp(-2 * T(tab.x1))
        ψ, ψu, ψt = _quintic(tab.cont, tab.nu, tab.nyc, 1 / (hi * hi) * (tab.nu / umax), y * (tab.nyc / ymax))
        ψhi = -2 * ψu * (tab.nu / umax) / (hi * hi * hi)
        ψy = ψt * (tab.nyc / ymax)
    else
        hx = (T(tab.x1) - T(tab.x0)) / tab.nx
        ψ, ψs, ψt = _quintic(tab.large, tab.nx, tab.ny, (x - T(tab.x0)) / hx, y * (tab.ny / ymax))
        ψhi = ψs / hx / hi
        ψy = ψt * (tab.ny / ymax)
    end
    ψlo = ψy / (1 + lo)
    h2 = hi * hi
    l2 = lo * lo
    R = h2 * (h2 + l2) * (1 + l2)
    Rhi = 2 * hi * (h2 + l2) * (1 + l2) + 2 * hi * h2 * (1 + l2)
    Rlo = h2 * (2 * lo * (1 + l2) + 2 * lo * (h2 + l2))
    phi = ψ / R
    return phi, ψhi / R - phi * Rhi / R, ψlo / R - phi * Rlo / R
end
