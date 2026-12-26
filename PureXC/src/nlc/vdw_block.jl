# The row sums of the vdW-DF term in Float32 and Float64, by blocks of pairs. The four regions of the kernel take different operations, so the
# pairs of a block are first listed by region, and each list is evaluated by loops that take the same path for every pair and so
# compute in vectors. The kernel itself is that of `vdw_kernel`: the loops call the same steps.

# Pairs per block: the work arrays of a block stay within the L1 cache.
const _BLOCK = 256

const _BlockFloat = Union{Float32, Float64}

# A vector of `_BLOCK` numbers in the work arrays of a block.
struct _BlockVector{T} <: AbstractVector{T}
    p::Ptr{T}
end
Base.size(::_BlockVector) = (_BLOCK,)
Base.IndexStyle(::Type{<:_BlockVector}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(v::_BlockVector, i::Int)
    @boundscheck checkbounds(v, i)
    return unsafe_load(v.p, i)
end
Base.@propagate_inbounds function Base.setindex!(v::_BlockVector{T}, x::T, i::Int) where {T}
    @boundscheck checkbounds(v, i)
    unsafe_store!(v.p, x, i)
    return v
end

# The memory of the work arrays: 13 vectors of numbers and 5 of indices. A row sum makes one that does not leave the call, so it lies on the
# stack: calls over disjoint ranges of points may run concurrently, and none allocates.
mutable struct _BlockMemory{T}
    numbers::NTuple{13 * _BLOCK, T}
    indices::NTuple{5 * _BLOCK, Int32}
    _BlockMemory{T}() where {T} = new{T}()
end

# The work arrays: R, the arguments d1 = R q0 and d2 = R q0′ of the kernel, φ and its partials with respect to them, in the order of the
# inner points; and in the order of a region's list max(d1, d2), min(d1, d2), the coordinates in the cell, the value and the partials of the cell and the
# word before it. `small`, `large`, `cont` and `asymptote` list the pairs of each region. Valid while the `_BlockMemory` is preserved.
struct _Block{T}
    R::_BlockVector{T}
    d1::_BlockVector{T}
    d2::_BlockVector{T}
    phi::_BlockVector{T}
    g1::_BlockVector{T}
    g2::_BlockVector{T}
    hi::_BlockVector{T}
    lo::_BlockVector{T}
    s::_BlockVector{T}
    t::_BlockVector{T}
    v::_BlockVector{T}
    vs::_BlockVector{T}
    vt::_BlockVector{T}
    offset::_BlockVector{Int32}
    small::_BlockVector{Int32}
    large::_BlockVector{Int32}
    cont::_BlockVector{Int32}
    asymptote::_BlockVector{Int32}
end

@inline function _block(memory::_BlockMemory{T}) where {T}
    p = pointer_from_objref(memory)
    numbers = ntuple(k -> _BlockVector{T}(Ptr{T}(p) + (k - 1) * _BLOCK * sizeof(T)), Val(13))
    first_index = Ptr{Int32}(p + fieldoffset(_BlockMemory{T}, 2))
    indices = ntuple(k -> _BlockVector{Int32}(first_index + (k - 1) * _BLOCK * sizeof(Int32)), Val(5))
    return _Block{T}(numbers..., indices...)
end

# In the loops below every index is at most the number `m ≤ _BLOCK` of pairs, or comes from a list, which holds indices at most `m`.
# `@inbounds` is needed: with every bounds check the half sum takes 1.04 to 1.31 times as long. The nightly tests run these loops with
# `--check-bounds=yes`, which turns an index out of range into an error.
# `ivdep`: the work arrays do not overlap, and a list holds an index once.

# Lists the pairs 1:m by region, and returns the lengths of the lists. Without a branch: every list gets the index, and only the
# list of the pair's region grows. Throws for a pair at R = 0.
@inline function _group_pairs!(c::_Block{T}, tab::VdWKernelTable, m::Int) where {T}
    nsmall = nlarge = ncont = nasymptote = 0
    smax, dasym, hi_cont = T(tab.smax), T(tab.dasym), T(tab.hi_cont)
    origin = false
    @inbounds for p in 1:m
        d1, d2 = c.d1[p], c.d2[p]
        S = d1 + d2
        origin |= !(S > zero(T))
        small = S < smax
        asymptote = !small & (min(d1, d2) >= dasym)
        cont = !small & !asymptote & (max(d1, d2) > hi_cont)
        i = p % Int32
        c.small[nsmall + 1] = i
        c.large[nlarge + 1] = i
        c.cont[ncont + 1] = i
        c.asymptote[nasymptote + 1] = i
        nsmall += small
        nasymptote += asymptote
        ncont += cont
        nlarge += !(small | asymptote | cont)
    end
    origin && _throw_vdw_origin()
    return nsmall, nlarge, ncont, nasymptote
end

@inline function _sort_arguments!(c::_Block{T}, list, m::Int) where {T}
    @inbounds @simd ivdep for p in 1:m
        d1, d2 = c.d1[list[p]], c.d2[list[p]]
        c.hi[p] = max(d1, d2)
        c.lo[p] = min(d1, d2)
    end
    return nothing
end

# From the grid coordinates in `s` and `t` to the value and the partials of the cells of the `n1 × n2` grid `cells`.
function _block_cells!(c::_Block{T}, cells::Vector, n1::Int, n2::Int, m::Int, ::Val{K}) where {T, K}
    @inbounds @simd ivdep for p in 1:m
        i = clamp(unsafe_trunc(Int32, c.s[p]), Int32(0), Int32(n1 - 1))
        j = clamp(unsafe_trunc(Int32, c.t[p]), Int32(0), Int32(n2 - 1))
        c.s[p] -= T(i)
        c.t[p] -= T(j)
        c.offset[p] = Int32(36) * (i + (n1 % Int32) * j)
    end
    @inbounds for p in 1:m
        v, vs, vt = _cell_value(cells, Int(c.offset[p]), c.s[p], c.t[p], Val(K))
        c.v[p] = v
        if K == 1
            c.vs[p] = vs
            c.vt[p] = vt
        end
    end
    return nothing
end

# Stores φ and, at order 1, its partials for pair `i`.
Base.@propagate_inbounds function _store_pair!(c::_Block, i, ::Val{K}, phi, g1, g2) where {K}
    c.phi[i] = phi
    if K == 1
        c.g1[i] = g1
        c.g2[i] = g2
    end
    return nothing
end
Base.@propagate_inbounds function _store_sorted!(c::_Block, i, k::Val, phi, dh, dl)
    ordered = c.d1[i] >= c.d2[i]
    return _store_pair!(c, i, k, phi, ifelse(ordered, dh, dl), ifelse(ordered, dl, dh))
end

function _large_pairs!(c::_Block{T}, tab::VdWKernelTable, m::Int, k::Val) where {T}
    _sort_arguments!(c, c.large, m)
    @inbounds @simd ivdep for p in 1:m
        c.s[p], c.t[p] = _large_coordinates(tab, c.hi[p], c.lo[p])
    end
    _block_cells!(c, _large_cells(tab, T), tab.nx, tab.ny, m, k)
    @inbounds @simd ivdep for p in 1:m
        _store_sorted!(c, c.large[p], k, _large_values(tab, c.v[p], c.vs[p], c.vt[p], c.hi[p], c.lo[p])...)
    end
    return nothing
end

function _cont_pairs!(c::_Block{T}, tab::VdWKernelTable, m::Int, k::Val) where {T}
    _sort_arguments!(c, c.cont, m)
    @inbounds @simd ivdep for p in 1:m
        c.s[p], c.t[p] = _cont_coordinates(tab, c.hi[p], c.lo[p])
    end
    _block_cells!(c, _cont_cells(tab, T), tab.nu, tab.nyc, m, k)
    @inbounds @simd ivdep for p in 1:m
        _store_sorted!(c, c.cont[p], k, _cont_values(tab, c.v[p], c.vs[p], c.vt[p], c.hi[p], c.lo[p])...)
    end
    return nothing
end

function _small_pairs!(c::_Block{T}, tab::VdWKernelTable, m::Int, k::Val) where {T}
    @inbounds @simd ivdep for p in 1:m
        c.s[p], c.t[p] = _small_coordinates(tab, c.d1[c.small[p]], c.d2[c.small[p]])
    end
    _block_cells!(c, _small_cells(tab, T), tab.ns, tab.nw, m, k)
    @inbounds @simd ivdep for p in 1:m
        i = c.small[p]
        _store_pair!(c, i, k, _small_values(tab, c.v[p], c.vs[p], c.vt[p], c.d1[i], c.d2[i])...)
    end
    return nothing
end

function _asymptote_pairs!(c::_Block, m::Int, k::Val)
    @inbounds @simd ivdep for p in 1:m
        i = c.asymptote[p]
        _store_pair!(c, i, k, _asymptote_values(c.d1[i], c.d2[i])...)
    end
    return nothing
end

# φ and, at order 1, its partials for the pairs 1:m whose arguments are in `d1` and `d2`.
@inline function _kernel_pairs!(c::_Block, tab::VdWKernelTable, m::Int, k::Val)
    nsmall, nlarge, ncont, nasymptote = _group_pairs!(c, tab, m)
    nlarge > 0 && _large_pairs!(c, tab, nlarge, k)
    nasymptote > 0 && _asymptote_pairs!(c, nasymptote, k)
    ncont > 0 && _cont_pairs!(c, tab, ncont, k)
    nsmall > 0 && _small_pairs!(c, tab, nsmall, k)
    return nothing
end

# R and the arguments of the kernel for point `i` and the points `js`.
@inline function _pair_arguments!(c::_Block{T}, ws::NLCWorkspace{T, 1}, i::Int, js::UnitRange{Int}) where {T}
    xi, yi, zi, qi = ws.x[i], ws.y[i], ws.z[i], ws.p[1][i]
    x, y, z, q = view(ws.x, js), view(ws.y, js), view(ws.z, js), view(ws.p[1], js)
    @inbounds @simd ivdep for p in 1:length(js)
        R = fast_sqrt(_nlc_square_distance(xi - x[p], yi - y[p], zi - z[p]))
        c.R[p] = R
        c.d1[p] = R * qi
        c.d2[p] = R * q[p]
    end
    return nothing
end

# Point `i` against every other kept point: the row sums of `_nlc_row` for the types with vector loops.
@inline _nlc_row(::VdWDFCorrelation{T}, k::Val{0}, ws::NLCWorkspace{T, 1}, i) where {T <: _BlockFloat} = _vdw_row(k, ws, Int(i))
@inline _nlc_row(::VdWDFCorrelation{T}, k::Val{1}, ws::NLCWorkspace{T, 1}, i) where {T <: _BlockFloat} = _vdw_row(k, ws, Int(i))

@inline function _vdw_row(k::Val, ws::NLCWorkspace{T, 1}, i::Int) where {T}
    memory = _BlockMemory{T}()
    return GC.@preserve memory _vdw_row!(_block(memory), k, ws, i)
end

function _vdw_row!(c::_Block{T}, k::Val{K}, ws::NLCWorkspace{T, 1}, i::Int) where {T, K}
    tab = VDW_KERNEL_TABLE
    A = B = zero(T)
    for j1 in 1:_BLOCK:ws.nkept
        js = j1:min(j1 + _BLOCK - 1, ws.nkept)
        m = length(js)
        _pair_arguments!(c, ws, i, js)
        own = i - j1 + 1
        # The point itself takes no part in the sum: it gets arguments inside a region and then the value 0.
        i in js && (c.d1[own] = c.d2[own] = 2 * T(tab.dasym))
        _kernel_pairs!(c, tab, m, k)
        i in js && _store_pair!(c, own, k, zero(T), zero(T), zero(T))
        q = view(ws.q, js)
        @inbounds @simd for p in 1:m
            A += q[p] * c.phi[p]
        end
        if K == 1
            @inbounds @simd for p in 1:m
                B += q[p] * (c.R[p] * c.g1[p])
            end
        end
    end
    return K == 0 ? (; A) : (; A, B = (B,))
end

_nlc_half_sum(::VdWDFCorrelation{T}, ::Val) where {T <: _BlockFloat} = true

# The sums of `_nlc_half_sums!` in `nlc.jl` for the types with vector loops.
_nlc_half_sums!(::VdWDFCorrelation{T}, k::Val{0}, ws::NLCWorkspace{T, 1}) where {T <: _BlockFloat} = _vdw_half_sums!(k, ws)
_nlc_half_sums!(::VdWDFCorrelation{T}, k::Val{1}, ws::NLCWorkspace{T, 1}) where {T <: _BlockFloat} = _vdw_half_sums!(k, ws)

function _vdw_half_sums!(k::Val, ws::NLCWorkspace{T, 1}) where {T}
    memory = _BlockMemory{T}()
    GC.@preserve memory _vdw_half_sums!(_block(memory), k, ws)
    return nothing
end

function _vdw_half_sums!(c::_Block{T}, k::Val{K}, ws::NLCWorkspace{T, 1}) where {T, K}
    n = ws.nkept
    acc = view(ws.acc, 1:((K + 1) * n))
    fill!(acc, zero(T))
    for i in 1:n
        qi = ws.q[i]
        A = B = zero(T)
        for j1 in (i + 1):_BLOCK:n
            js = j1:min(j1 + _BLOCK - 1, n)
            m = length(js)
            _pair_arguments!(c, ws, i, js)
            _kernel_pairs!(c, VDW_KERNEL_TABLE, m, k)
            q, a = view(ws.q, js), view(acc, js)
            @inbounds @simd ivdep for p in 1:m
                A += q[p] * c.phi[p]
                a[p] += qi * c.phi[p]
            end
            if K == 1
                b = view(acc, js .+ n)
                @inbounds @simd ivdep for p in 1:m
                    B += q[p] * (c.R[p] * c.g1[p])
                    b[p] += qi * (c.R[p] * c.g2[p])
                end
            end
        end
        acc[i] += A
        K == 1 && (acc[n + i] += B)
    end
    return nothing
end
