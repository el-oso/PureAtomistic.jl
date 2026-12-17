# The vdW-DF kernel φ(d, d′) of Dion et al., Phys. Rev. Lett. 92, 246401 (2004), Eqs. (14)-(16), from a
# committed table of Chebyshev series (`data/vdw_kernel_table.txt`, written by
# `test/scans/vdw_kernel_generator.jl`). Three regions, with S = d + d′, d = max, d′ = min:
#
# - small (S < smax): φ = G(S, w) − (2/π) ln S with w = ((d − d′)/S)². φ diverges logarithmically as
#   both arguments go to zero; G is analytic in S, and a Chebyshev series in (S, w) represents it.
# - large (S ≥ smax, d′ < dasym): ψ = φ R, R = d²(d² + d′²)(1 + d′²), as patches of Chebyshev series in
#   x = ln d and y = ln(1 + d′). Above d = exp(xmax), ψ is continued by a cubic in 1/d².
# - asymptote (d′ ≥ dasym): φ = −C/(d² d′² (d² + d′²)), C = 12 (4π/9)³ (Dion Eq. 17), whose relative
#   error is below 1e-11 there.
#
# The two arguments enter through their sum and the square of their difference, and through their
# order, so the value is exactly symmetric.

"""
    VdWKernelTable

The Chebyshev series of the vdW-DF kernel; see [`vdw_kernel`](@ref).
"""
struct VdWKernelTable
    ns::Int
    nw::Int
    smax::Float64
    small::Vector{Float64}
    nl::Int
    dasym::Float64
    xedges::Vector{Float64}
    yedges::Vector{Float64}
    large::Vector{Float64}
end

# Value and derivative of Σ_{j<n} c[o + j·stride] T_j(t) (Clenshaw).
@inline function _cheb_series(c::AbstractVector, o::Int, stride::Int, n::Int, t)
    z = zero(t)
    b1 = z
    b2 = z
    d1 = z
    d2 = z
    for j in (n - 1):-1:1
        b0 = muladd(2t, b1, oftype(z, c[o + j * stride]) - b2)
        d0 = muladd(2t, d1, 2b1 - d2)
        b2 = b1
        b1 = b0
        d2 = d1
        d1 = d0
    end
    return muladd(t, b1, oftype(z, c[o]) - b2), muladd(t, d1, b1 - d2)
end

# Value and both partials of Σ c[o + a + n1·b] T_a(s) T_b(t) over a < n1, b < n2.
@inline function _cheb_series2(c::AbstractVector, o::Int, n1::Int, n2::Int, s, t)
    z = zero(s * t)
    f1 = z
    f2 = z
    g1 = z
    g2 = z
    h1 = z
    h2 = z
    for a in (n1 - 1):-1:1
        r, rd = _cheb_series(c, o + a, n1, n2, t)
        f0 = muladd(2s, f1, r - f2)
        g0 = muladd(2s, g1, 2 * f1 - g2)
        h0 = muladd(2s, h1, rd - h2)
        f2 = f1
        f1 = f0
        g2 = g1
        g1 = g0
        h2 = h1
        h1 = h0
    end
    r, rd = _cheb_series(c, o, n1, n2, t)
    return muladd(s, f1, r - f2), muladd(s, g1, f1 - g2), muladd(s, h1, rd - h2)
end

const _VDW_C = 12 * (4 * π / 9)^3

# The next line of the table, advancing the cursor `pos`.
function _vdw_line(lines::Vector{String}, pos::Base.RefValue{Int})
    v = lines[pos[]]
    pos[] += 1
    return v
end

function _read_vdw_kernel_table(path::AbstractString)
    lines = filter(l -> !isempty(l) && !startswith(l, '#'), readlines(path))
    pos = Ref(1)
    small_head = split(_vdw_line(lines, pos))
    small_head[1] == "small" || error("vdW kernel table: expected the small header")
    ns = parse(Int, small_head[2])
    nw = parse(Int, small_head[3])
    smax = parse(Float64, small_head[4])
    small = [parse(Float64, _vdw_line(lines, pos)) for _ in 1:(ns * nw)]
    large_head = split(_vdw_line(lines, pos))
    large_head[1] == "large" || error("vdW kernel table: expected the large header")
    nl = parse(Int, large_head[2])
    nx = parse(Int, large_head[3])
    ny = parse(Int, large_head[4])
    dasym = parse(Float64, large_head[5])
    xedges = [parse(Float64, _vdw_line(lines, pos)) for _ in 1:nx]
    yedges = [parse(Float64, _vdw_line(lines, pos)) for _ in 1:ny]
    large = [parse(Float64, _vdw_line(lines, pos)) for _ in 1:((nx - 1) * (ny - 1) * nl * nl)]
    pos[] == length(lines) + 1 || error("vdW kernel table: trailing data")
    return VdWKernelTable(ns, nw, smax, small, nl, dasym, xedges, yedges, large)
end

include_dependency("data/vdw_kernel_table.txt")
const VDW_KERNEL_TABLE = _read_vdw_kernel_table(joinpath(@__DIR__, "data", "vdw_kernel_table.txt"))

@inline function _patch_index(edges::Vector{Float64}, v)
    return clamp(searchsortedlast(edges, v), 1, length(edges) - 1)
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
        G, GS, Gw = _cheb_series2(tab.small, 1, tab.ns, tab.nw, 2 * S / T(tab.smax) - 1, 2 * w - 1)
        dG_dS = GS * 2 / T(tab.smax)
        dG_dw = Gw * 2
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

# (ψ, ∂ψ/∂x, ∂ψ/∂y) of the table at x ≤ xmax and y.
@inline function _large_psi(tab::VdWKernelTable, x::T, y::T) where {T <: Real}
    ix = _patch_index(tab.xedges, x)
    iy = _patch_index(tab.yedges, y)
    nx = length(tab.xedges) - 1
    x0 = tab.xedges[ix]
    x1 = tab.xedges[ix + 1]
    y0 = tab.yedges[iy]
    y1 = tab.yedges[iy + 1]
    s = (2 * x - T(x0 + x1)) / T(x1 - x0)
    t = (2 * y - T(y0 + y1)) / T(y1 - y0)
    o = 1 + ((iy - 1) * nx + (ix - 1)) * tab.nl^2
    ψ, ψs, ψt = _cheb_series2(tab.large, o, tab.nl, tab.nl, s, t)
    return ψ, ψs * 2 / T(x1 - x0), ψt * 2 / T(y1 - y0)
end

# Ratio of the continuation nodes d_k = d_max / _CONTINUATION_RATIO^k, k = 0…3.
const _CONTINUATION_RATIO = 1.5

# Value and v-derivative at v of the cubic through the four points (v_k, f_k).
@inline function _lagrange4(vs::NTuple{4}, fs::NTuple{4}, v)
    f = zero(v)
    df = zero(v)
    for k in 1:4
        num = one(v)
        den = one(v)
        dnum = zero(v)
        for j in 1:4
            j == k && continue
            dnum = dnum * (v - vs[j]) + num
            num *= v - vs[j]
            den *= vs[k] - vs[j]
        end
        f += fs[k] * num / den
        df += fs[k] * dnum / den
    end
    return f, df
end

# (φ, ∂φ/∂hi, ∂φ/∂lo) in the large region. Above d = exp(xmax), ψ and ∂ψ/∂y are continued by the
# cubic in v = 1/d² through the table at d_k = exp(xmax)/1.5^k: ψ is a power series in v whose terms fall
# by a factor of about 1e-2 per order at the end of the table.
@inline function _large_region(tab::VdWKernelTable, hi::T, lo::T) where {T <: Real}
    xmax = T(tab.xedges[end])
    x = log(hi)
    y = log1p(lo)
    if x > xmax
        step = log(T(_CONTINUATION_RATIO))
        p0 = _large_psi(tab, xmax, y)
        p1 = _large_psi(tab, xmax - step, y)
        p2 = _large_psi(tab, xmax - 2 * step, y)
        p3 = _large_psi(tab, xmax - 3 * step, y)
        vs = (exp(-2 * xmax), exp(-2 * (xmax - step)), exp(-2 * (xmax - 2 * step)), exp(-2 * (xmax - 3 * step)))
        v = 1 / (hi * hi)
        ψ, dψdv = _lagrange4(vs, (p0[1], p1[1], p2[1], p3[1]), v)
        ψy, _ = _lagrange4(vs, (p0[3], p1[3], p2[3], p3[3]), v)
        ψhi = -2 * dψdv / (hi * hi * hi)
    else
        ψ, ψx, ψy = _large_psi(tab, x, y)
        ψhi = ψx / hi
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
