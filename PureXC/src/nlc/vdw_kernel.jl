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
# numbers), so the interpolant is C² across cells; evaluation uses the monomial coefficients of each cell.
# The two arguments enter through their sum and the square of their difference, and through their order,
# so the value is exactly symmetric.

"""
    VdWKernelTable

The Hermite grids of the vdW-DF kernel; see [`vdw_kernel`](@ref). Each grid is a vector of nodes of nine
numbers `∂ᵃ_s ∂ᵇ_t f` for a, b = 0, 1, 2 in grid units, with `a` varying fastest. The `*_cells` vectors hold
the 36 monomial coefficients of each cell, converted from the nodes once when the table is read.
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
    small_cells::Vector{Float64}
    large_cells::Vector{Float64}
    cont_cells::Vector{Float64}
end

const _VDW_C = 12 * (4 * π / 9)^3
const _VDW_TABLE_MAGIC = 20261217.0
const _VDW_HEADER_WORDS = 11

# The nodes of the grid of `n1 × n2` cells, 9 (n1 + 1)(n2 + 1) words from word `first` of `words`; an
# error if `words` ends before them.
function _vdw_grid(words::AbstractVector{Float64}, first::Int, n1::Int, n2::Int)
    count = 9 * (n1 + 1) * (n2 + 1)
    first + count - 1 <= length(words) || error("vdW kernel table: truncated data")
    return words[first:(first + count - 1)]
end

# The file is read with `readbytes!` to the end: `read(path)` sizes its buffer by `stat`, which boxes.
function _read_vdw_kernel_table(path::AbstractString)
    bytes = open(io -> (b = UInt8[]; readbytes!(io, b, typemax(Int)); b), path)
    words = ltoh.(reinterpret(Float64, bytes))
    length(words) >= _VDW_HEADER_WORDS && words[1] == _VDW_TABLE_MAGIC || error("vdW kernel table: expected the table header")
    ns, nw = Int(words[2]), Int(words[3])
    nx, ny, nu, nyc = Int(words[7]), Int(words[8]), Int(words[9]), Int(words[10])
    small = _vdw_grid(words, _VDW_HEADER_WORDS + 1, ns, nw)
    large = _vdw_grid(words, _VDW_HEADER_WORDS + 1 + length(small), nx, ny)
    cont = _vdw_grid(words, _VDW_HEADER_WORDS + 1 + length(small) + length(large), nu, nyc)
    _VDW_HEADER_WORDS + length(small) + length(large) + length(cont) == length(words) || error("vdW kernel table: trailing data")
    return VdWKernelTable(ns, nw, words[4], words[5], words[6], nx, ny, nu, nyc, words[11], small, large, cont, _vdw_cells(small, ns, nw), _vdw_cells(large, nx, ny), _vdw_cells(cont, nu, nyc))
end


# Double-double arithmetic for the node-to-monomial conversion: every operation below is an error-free
# transformation up to a rounding of the low word, so a converted coefficient is correct to about 2⁻¹⁰⁶
# relative to the largest term that entered it.
struct _DD
    hi::Float64
    lo::Float64
end

@inline function _dd_two_sum(a::Float64, b::Float64)
    s = a + b
    bb = s - a
    return _DD(s, (a - (s - bb)) + (b - bb))
end

@inline function _dd_add(x::_DD, y::_DD)
    s = _dd_two_sum(x.hi, y.hi)
    t = _dd_two_sum(x.lo, y.lo)
    u = _dd_two_sum(s.hi, s.lo + t.hi)
    v = _dd_two_sum(u.hi, u.lo + t.lo)
    return _DD(v.hi, v.lo)
end

@inline _dd_neg(x::_DD) = _DD(-x.hi, -x.lo)

# `c * x` for a small exactly representable constant `c`.
@inline function _dd_scale(c::Float64, x::_DD)
    p = c * x.hi
    s = _dd_two_sum(p, fma(c, x.hi, -p) + c * x.lo)
    return _DD(s.hi, s.lo)
end

@inline _dd_lin(a::Float64, x::_DD, b::Float64, y::_DD, c::Float64, z::_DD) = _dd_add(_dd_add(_dd_scale(a, x), _dd_scale(b, y)), _dd_scale(c, z))

# The six monomial coefficients of the quintic on [0, 1] with values, slopes and curvatures `f0, d0, s0` at 0
# and `f1, d1, s1` at 1.
@inline function _hermite_monomials(f0::_DD, d0::_DD, s0::_DD, f1::_DD, d1::_DD, s1::_DD)
    a2 = _dd_scale(0.5, s0)
    r1 = _dd_add(f1, _dd_neg(_dd_add(_dd_add(f0, d0), a2)))
    r2 = _dd_add(d1, _dd_neg(_dd_add(d0, _dd_scale(2.0, a2))))
    r3 = _dd_add(s1, _dd_neg(_dd_scale(2.0, a2)))
    return (f0, d0, a2, _dd_lin(10.0, r1, -4.0, r2, 0.5, r3), _dd_lin(-15.0, r1, 7.0, r2, -1.0, r3), _dd_lin(6.0, r1, -3.0, r2, 0.5, r3))
end

@inline _dd_node(nodes::Vector{Float64}, o::Int, b::Int) = (_DD(nodes[o + 3b], 0.0), _DD(nodes[o + 3b + 1], 0.0), _DD(nodes[o + 3b + 2], 0.0))

# Node `(i, j)` offsets of the `n1 × n2` cell grid in `nodes`.
@inline _node_offset(n1::Int, i::Int, j::Int) = 9 * (i + (n1 + 1) * j) + 1

# The monomial coefficients `c[k + 6l + 1]` of sᵏ tˡ, k, l = 0…5, of cell `(i, j)` of the Hermite grid `nodes`,
# written at `cells[o + 1 : o + 36]`.
function _cell_monomials!(cells::Vector{Float64}, o::Int, nodes::Vector{Float64}, n1::Int, i::Int, j::Int)
    o00 = _node_offset(n1, i, j)
    o10 = o00 + 9
    o01 = o00 + 9 * (n1 + 1)
    o11 = o01 + 9
    # Along s for the three t-orders at t = 0 and at t = 1.
    m0 = ntuple(b -> _hermite_monomials(_dd_node(nodes, o00, b - 1)..., _dd_node(nodes, o10, b - 1)...), Val(3))
    m1 = ntuple(b -> _hermite_monomials(_dd_node(nodes, o01, b - 1)..., _dd_node(nodes, o11, b - 1)...), Val(3))
    for k in 1:6
        col = _hermite_monomials(m0[1][k], m0[2][k], m0[3][k], m1[1][k], m1[2][k], m1[3][k])
        for l in 1:6
            cells[o + k + 6 * (l - 1)] = col[l].hi + col[l].lo
        end
    end
    return cells
end

# The monomial cells, 36 numbers each, of the `n1 × n2` cells of the Hermite grid `nodes`, with cell
# `(i, j)` at word `36 (i + n1 j)`.
function _vdw_cells(nodes::Vector{Float64}, n1::Int, n2::Int)
    cells = Vector{Float64}(undef, 36 * n1 * n2)
    for j in 0:(n2 - 1), i in 0:(n1 - 1)
        _cell_monomials!(cells, 36 * (i + n1 * j), nodes, n1, i, j)
    end
    return cells
end

# Row `k` of a cell at `t`: the polynomial in t of the coefficients of sᵏ, and its t-derivative.
@inline function _cell_row(cells::Vector{Float64}, b::Int, t::T) where {T <: Real}
    c5 = T(cells[b + 31])
    v = c5 * t + T(cells[b + 25])
    d = c5
    d = d * t + v
    v = v * t + T(cells[b + 19])
    d = d * t + v
    v = v * t + T(cells[b + 13])
    d = d * t + v
    v = v * t + T(cells[b + 7])
    d = d * t + v
    v = v * t + T(cells[b + 1])
    return v, d
end

# Value and partials with respect to `s` and `t`, in grid units, of the biquintic Hermite interpolant of the
# `n1 × n2` cells `cells` at the grid coordinates (`s`, `t`); coordinates outside the grid use the nearest
# cell. Horner form on monomial coefficients: the Hermite basis form cancels terms of size 10-60 times the
# result, which costs digits in the derivative.
@inline function _quintic(cells::Vector{Float64}, n1::Int, n2::Int, s::T, t::T) where {T <: Real}
    i = clamp(floor(Int, s), 0, n1 - 1)
    j = clamp(floor(Int, t), 0, n2 - 1)
    o = 36 * (i + n1 * j)
    x = s - i
    y = t - j
    r0, d0 = _cell_row(cells, o, y)
    r1, d1 = _cell_row(cells, o + 1, y)
    r2, d2 = _cell_row(cells, o + 2, y)
    r3, d3 = _cell_row(cells, o + 3, y)
    r4, d4 = _cell_row(cells, o + 4, y)
    r5, d5 = _cell_row(cells, o + 5, y)
    v = r5 * x + r4
    ds = r5
    dt = d5 * x + d4
    ds = ds * x + v
    v = v * x + r3
    dt = dt * x + d3
    ds = ds * x + v
    v = v * x + r2
    dt = dt * x + d2
    ds = ds * x + v
    v = v * x + r1
    dt = dt * x + d1
    ds = ds * x + v
    v = v * x + r0
    dt = dt * x + d0
    return v, ds, dt
end


include_dependency("data/vdw_kernel_table.bin")
const VDW_KERNEL_TABLE = _read_vdw_kernel_table(joinpath(@__DIR__, "data", "vdw_kernel_table.bin"))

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
        G, Gs, Gw = _quintic(tab.small_cells, tab.ns, tab.nw, S * T(tab.ns / tab.smax), w * T(tab.nw))
        dG_dS = Gs * T(tab.ns / tab.smax)
        dG_dw = Gw * T(tab.nw)
        two_over_pi = 2 / T(π)
        return (; phi = G - two_over_pi * log(S), dphi_dd1 = dG_dS + (dG_dw * 4 * r) * d2 / (S * S) - two_over_pi / S)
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
        ψ, ψu, ψt = _quintic(tab.cont_cells, tab.nu, tab.nyc, 1 / (hi * hi) * (tab.nu / umax), y * (tab.nyc / ymax))
        ψhi = -2 * ψu * (tab.nu / umax) / (hi * hi * hi)
        ψy = ψt * (tab.nyc / ymax)
    else
        hx = (T(tab.x1) - T(tab.x0)) / tab.nx
        ψ, ψs, ψt = _quintic(tab.large_cells, tab.nx, tab.ny, (x - T(tab.x0)) / hx, y * (tab.ny / ymax))
        ψhi = ψs / hx / hi
        ψy = ψt * (tab.ny / ymax)
    end
    ψlo = ψy / (1 + lo)
    h2 = hi * hi
    l2 = lo * lo
    R = h2 * (h2 + l2) * (1 + l2)
    isfinite(R) || return _large_region_far(ψ, ψhi, ψlo, hi, lo)
    Rhi = (2 * hi * (h2 + l2)) * (1 + l2) + (2 * hi * h2) * (1 + l2)
    Rlo = h2 * (2 * lo * (1 + l2) + 2 * lo * (h2 + l2))
    phi = ψ / R
    return phi, ψhi / R - phi * Rhi / R, ψlo / R - phi * Rlo / R
end

# `_large_region` where R overflows: the division by R as a chain of divisions by its factors, and the
# logarithmic derivatives of R, so that φ and its partials underflow towards zero instead of forming 0·∞.
@noinline function _large_region_far(ψ::T, ψhi::T, ψlo::T, hi::T, lo::T) where {T <: Real}
    s2 = hi * hi + lo * lo
    l1 = 1 + lo * lo
    inv_R(v) = v / hi / hi / s2 / l1
    phi = inv_R(ψ)
    return phi, inv_R(ψhi) - phi * (2 / hi + 2 * hi / s2), inv_R(ψlo) - phi * (2 * lo / l1 + 2 * lo / s2)
end
