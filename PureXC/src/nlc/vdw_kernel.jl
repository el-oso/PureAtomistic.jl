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
`small_cells32`, `large_cells32` and `cont_cells32` are the same rounded to `Float32`. `fs`, `fw`, `fx`, `fy`, `fu` and `fyc` are the
grid units per unit of S, w, x, y, u and y (the large grid and its continuation), and `hi_cont` = exp(x1) is where the continuation begins:
Float64 numbers that define the interpolant in every number type.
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
    small_cells32::Vector{Float32}
    large_cells32::Vector{Float32}
    cont_cells32::Vector{Float32}
    hi_cont::Float64
    fs::Float64
    fw::Float64
    fx::Float64
    fy::Float64
    fu::Float64
    fyc::Float64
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
    smax, x0, x1, dasym = words[4], words[5], words[6], words[11]
    cells = (_vdw_cells(small, ns, nw), _vdw_cells(large, nx, ny), _vdw_cells(cont, nu, nyc))
    ymax = log1p(dasym)
    return VdWKernelTable(
        ns, nw, smax, x0, x1, nx, ny, nu, nyc, dasym, small, large, cont, cells..., map(c -> Vector{Float32}(c), cells)...,
        exp(x1), ns / smax, nw, nx / (x1 - x0), ny / ymax, nu * exp(2 * x1), nyc / ymax,
    )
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

include_dependency("data/vdw_kernel_table.bin")
const VDW_KERNEL_TABLE = _read_vdw_kernel_table(joinpath(@__DIR__, "data", "vdw_kernel_table.bin"))

@noinline # The monomial cells in the number type of the evaluation; any type but Float32 converts the Float64 numbers one by one.
@inline _small_cells(tab::VdWKernelTable, ::Type) = tab.small_cells
@inline _large_cells(tab::VdWKernelTable, ::Type) = tab.large_cells
@inline _cont_cells(tab::VdWKernelTable, ::Type) = tab.cont_cells
@inline _small_cells(tab::VdWKernelTable, ::Type{Float32}) = tab.small_cells32
@inline _large_cells(tab::VdWKernelTable, ::Type{Float32}) = tab.large_cells32
@inline _cont_cells(tab::VdWKernelTable, ::Type{Float32}) = tab.cont_cells32

# Six numbers for the six rows of a cell. In Float64 and Float32 they are one LLVM vector: the compiler does not form the vector
# operations of the six rows from six scalars.
const _Six{T} = NTuple{6, VecElement{T}}

for (T, scalar, suffix, align) in ((Float64, "double", "f64", 8), (Float32, "float", "f32", 4))
    vector = "<6 x $scalar>"
    fma_ir = """
    declare $vector @llvm.fma.v6$suffix($vector, $vector, $vector)
    define $vector @entry($vector %0, $vector %1, $vector %2) alwaysinline {
      %r = call $vector @llvm.fma.v6$suffix($vector %0, $vector %1, $vector %2)
      ret $vector %r
    }
    """
    @eval @inline _six_fma(a::_Six{$T}, b::_Six{$T}, c::_Six{$T}) =
        Base.llvmcall(($fma_ir, "entry"), _Six{$T}, Tuple{_Six{$T}, _Six{$T}, _Six{$T}}, a, b, c)
    @eval @inline _six_load(p::Ptr{$T}) = Base.llvmcall($("%q = load $vector, ptr %0, align $align\nret $vector %q"), _Six{$T}, Tuple{Ptr{$T}}, p)
end

@inline _six(x::T) where {T <: Union{Float32, Float64}} = (v = VecElement(x); (v, v, v, v, v, v))
@inline _six(x::Real) = (x, x, x, x, x, x)
@inline _six_numbers(a::_Six) = map(e -> e.value, a)
@inline _six_numbers(a::NTuple{6, Real}) = a
@inline _six_fma(a::NTuple{6, T}, b::NTuple{6, T}, c::NTuple{6, T}) where {T <: Real} = map(muladd, a, b, c)

# The rows 0 to 5 of the coefficients of t⁰, …, t⁵ (the columns) of the cell that begins after word `o`.
@inline _cell_columns(cells::Vector{Float64}, o::Int, ::Type{Float64}) = _load_columns(cells, o)
@inline _cell_columns(cells::Vector{Float32}, o::Int, ::Type{Float32}) = _load_columns(cells, o)
@inline function _load_columns(cells::Vector{T}, o::Int) where {T}
    checkbounds(cells, o + 1)
    checkbounds(cells, o + 36)
    return GC.@preserve cells (p = pointer(cells, o + 1); ntuple(l -> _six_load(p + 6 * (l - 1) * sizeof(T)), Val(6)))
end
@inline _cell_columns(cells::Vector{Float64}, o::Int, ::Type{T}) where {T <: Real} =
    ntuple(l -> ntuple(k -> T(cells[o + 6 * (l - 1) + k]), Val(6)), Val(6))

# Value and, at order 1, the partials with respect to `x` and `y`, of the biquintic polynomial of the cell after word `o` at the
# coordinates `x`, `y` in the cell. Horner form on monomial coefficients, in y for the six rows at once and then in x: the Hermite
# basis form cancels terms of size 10-60 times the result, which costs digits in the derivative.
@inline function _cell_value(cells::Vector, o::Int, x::T, y::T, ::Val{K}) where {T <: Real, K}
    c0, c1, c2, c3, c4, c5 = _cell_columns(cells, o, T)
    t = _six(y)
    v4 = _six_fma(c5, t, c4)
    v3 = _six_fma(v4, t, c3)
    v2 = _six_fma(v3, t, c2)
    v1 = _six_fma(v2, t, c1)
    r0, r1, r2, r3, r4, r5 = _six_numbers(_six_fma(v1, t, c0))
    a4 = muladd(r5, x, r4)
    a3 = muladd(a4, x, r3)
    a2 = muladd(a3, x, r2)
    a1 = muladd(a2, x, r1)
    a0 = muladd(a1, x, r0)
    K == 0 && return a0, zero(T), zero(T)
    ds = muladd(muladd(muladd(muladd(r5, x, a4), x, a3), x, a2), x, a1)
    d0, d1, d2, d3, d4, d5 = _six_numbers(_six_fma(_six_fma(_six_fma(_six_fma(c5, t, v4), t, v3), t, v2), t, v1))
    dt = muladd(muladd(muladd(muladd(muladd(d5, x, d4), x, d3), x, d2), x, d1), x, d0)
    return a0, ds, dt
end

# The cell of the grid coordinate `s` in a grid of `n` cells; a coordinate outside the grid takes the nearest cell.
@inline _cell_index(s::Real, n::Int) = clamp(floor(Int, s), 0, n - 1)
@inline _cell_index(s::Union{Float32, Float64}, n::Int) = Int(clamp(unsafe_trunc(Int32, s), Int32(0), Int32(n - 1)))

# `_cell_value` at the grid coordinates (`s`, `t`) of the `n1 × n2` cells `cells`.
@inline function _quintic(cells::Vector, n1::Int, n2::Int, s::T, t::T, k::Val) where {T <: Real}
    i = _cell_index(s, n1)
    j = _cell_index(t, n2)
    return _cell_value(cells, 36 * (i + n1 * j), s - T(i), t - T(j), k)
end

# The steps of the three tabulated regions around the cell: grid coordinates before it, φ and its partials after it. The scalar
# kernel below and the loops over a block of pairs (`vdw_block.jl`) share them.

@inline function _small_coordinates(tab::VdWKernelTable, d1::T, d2::T) where {T <: Real}
    S = d1 + d2
    r = (d1 - d2) / S
    return S * T(tab.fs), r * r * T(tab.fw)
end

# (φ, ∂φ/∂d1, ∂φ/∂d2) from G and its partials in grid units; the exchange of d1 and d2 changes the sign of r alone.
@inline function _small_values(tab::VdWKernelTable, G::T, Gs::T, Gw::T, d1::T, d2::T) where {T <: Real}
    two_over_pi = T(2 / π)
    S = d1 + d2
    iS = one(T) / S
    phi = G - two_over_pi * fast_log(S)
    dS = Gs * T(tab.fs) - two_over_pi * iS
    dw = (((Gw * T(tab.fw)) * 4) * ((d1 - d2) * iS)) * (iS * iS)
    return phi, dS + dw * d2, dS - dw * d1
end

@inline _large_coordinates(tab::VdWKernelTable, hi::T, lo::T) where {T <: Real} =
    (fast_log(hi) - T(tab.x0)) * T(tab.fx), fast_log1p(lo) * T(tab.fy)

# (φ, ∂φ/∂hi, ∂φ/∂lo) from ψ and its partials with respect to hi and y. The reciprocals of hi, 1 + lo, s2 = hi² + lo² and l1 = 1 + lo² enter
# as factors, and the partials of R as logarithmic derivatives, so that φ and its partials underflow towards zero where R overflows.
@inline function _psi_values(ψ::T, ψhi::T, ψy::T, hi::T, lo::T, ihi::T, iu::T, is2::T, il1::T) where {T <: Real}
    iR = ((ihi * ihi) * is2) * il1
    phi = ψ * iR
    return phi, ψhi * iR - 2 * phi * (ihi + hi * is2), ψy * iu * iR - 2 * phi * (lo * (il1 + is2))
end

# Below the continuation hi is bounded, and the four reciprocals come from one division.
@inline function _large_values(tab::VdWKernelTable, ψ::T, ψs::T, ψt::T, hi::T, lo::T) where {T <: Real}
    u = one(T) + lo
    s2 = hi * hi + lo * lo
    l1 = one(T) + lo * lo
    hu = hi * u
    sl = s2 * l1
    inverse = one(T) / (hu * sl)
    ihu = inverse * sl
    isl = inverse * hu
    ihi = ihu * u
    return _psi_values(ψ, ψs * T(tab.fx) * ihi, ψt * T(tab.fy), hi, lo, ihi, ihu * hi, isl * l1, isl * s2)
end

@inline _cont_coordinates(tab::VdWKernelTable, hi::T, lo::T) where {T <: Real} = T(tab.fu) / (hi * hi), fast_log1p(lo) * T(tab.fyc)

@inline function _cont_values(tab::VdWKernelTable, ψ::T, ψu::T, ψt::T, hi::T, lo::T) where {T <: Real}
    ihi = one(T) / hi
    ψhi = (((-2 * ψu) * T(tab.fu)) * ihi) * (ihi * ihi)
    return _psi_values(ψ, ψhi, ψt * T(tab.fyc), hi, lo, ihi, one(T) / (one(T) + lo), one(T) / (hi * hi + lo * lo), one(T) / (one(T) + lo * lo))
end

# φ = −C/(d1² d2² (d1² + d2²)) and its partials.
@inline function _asymptote_values(d1::T, d2::T) where {T <: Real}
    i1 = one(T) / d1
    i2 = one(T) / d2
    is2 = one(T) / (d1 * d1 + d2 * d2)
    phi = -T(_VDW_C) * ((i1 * i1) * (i2 * i2) * is2)
    return phi, -2 * phi * (i1 + d1 * is2), -2 * phi * (i2 + d2 * is2)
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
    if S < tab.smax
        s, t = _small_coordinates(tab, d1, d2)
        phi, g1, _ = _small_values(tab, _quintic(_small_cells(tab, T), tab.ns, tab.nw, s, t, Val(1))..., d1, d2)
        return (; phi, dphi_dd1 = g1)
    end
    hi = max(d1, d2)
    lo = min(d1, d2)
    if lo >= T(tab.dasym)
        phi, g1, _ = _asymptote_values(d1, d2)
        return (; phi, dphi_dd1 = g1)
    end
    phi, dh, dl = if hi > T(tab.hi_cont)
        s, t = _cont_coordinates(tab, hi, lo)
        _cont_values(tab, _quintic(_cont_cells(tab, T), tab.nu, tab.nyc, s, t, Val(1))..., hi, lo)
    else
        s, t = _large_coordinates(tab, hi, lo)
        _large_values(tab, _quintic(_large_cells(tab, T), tab.nx, tab.ny, s, t, Val(1))..., hi, lo)
    end
    return (; phi, dphi_dd1 = d1 >= d2 ? dh : dl)
end
