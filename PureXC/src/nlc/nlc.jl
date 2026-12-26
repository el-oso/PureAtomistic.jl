# Nonlocal correlation on a grid.
#
# Both kernels (VV10 and vdW-DF) have the form
#
#     E = (1/2) Σ_i Σ_j q_i q_j Φ(R_ij; p_i, p_j)  +  β Σ_i w_i n_i,        q_i = w_i n_i,
#
# with the diagonal included (unless `_nlc_omit_diagonal(term)` is true) and per-point parameters p_i
# (a tuple of `_nlc_nparams(term)` numbers) that are functions of the density n_i and the contracted
# gradient γ_i. With
#
#     A_i    = Σ_j q_j Φ_ij,
#     B_i(m) = Σ_j q_j ∂Φ_ij/∂p_i(m),
#
# the energy density and the potential are
#
#     e_i      = n_i (β + A_i / 2),
#     vrho_i   = β + A_i + n_i Σ_m ∂p_i(m)/∂n_i · B_i(m),
#     vsigma_i = n_i Σ_m ∂p_i(m)/∂γ_i · B_i(m),
#
# which are, divided by w_i, the exact partial derivatives of the discrete energy with respect to n_i
# and γ_i (the kernel is symmetric under exchange of its two points, which makes the first-slot
# partial of the diagonal term the whole derivative; an omitted diagonal contributes nothing).
#
# A kernel type `K <: NonlocalCorrelation{T}` supplies:
#
# - `_nlc_nparams(term)`: the number of per-point parameters;
# - `_nlc_point(term, Val(k), n, γ)`: `(; p)` at k = 0 and `(; p, dn, dg)` at k = 1, the tuples of
#   parameters and of their first partials with respect to n and γ;
# - `_nlc_pair(term, Val(k), R2, pi, pj)`: `(; phi)` at k = 0 and `(; phi, dphi)` at k = 1, the kernel
#   (divided by `_nlc_scale(term)`) and its partials with respect to the parameters `pi` of the outer
#   point, for the squared distance `R2` and the parameter tuples `pi` and `pj`;
# - optionally `_nlc_omit_diagonal(term)` (default false): the row sums leave out the term j = i, for a kernel
#   that is singular at R = 0;
# - `_nlc_beta(term)` (default 0), `_nlc_scale(term)` (default 1) and `_nlc_density_threshold(term)`
#   (default the field `density`).
# - optionally `_nlc_half_sum(term, k)` (default false) and `_nlc_pair_both(term, k, R2, pi, pj)`:
#   a term whose pair function is symmetric under exchange of its points may evaluate each unordered
#   pair once on a whole-grid call of the request `k`; the pair hook then returns `(; phi, dphi_i, dphi_j)`, the
#   partials with respect to the parameters of the first and of the second point. A term with a loop of its own instead
#   defines `_nlc_row` or `_nlc_half_sums!` (`vdw_block.jl`).
#
# The pair hook is selected by the request, `Val(0)` or `Val(1)`; any other request throws. Outputs are
# named tuples so that a field can be added.

"""
    NonlocalCorrelation{T}

A nonlocal correlation term in the number type `T`: a functional of the whole grid, not of one point,
so it is not an [`AbstractFunctional`](@ref). It is evaluated by [`nlc_workspace`](@ref),
[`nlc_prepare!`](@ref), [`nlc_accumulate!`](@ref) and [`nlc_evaluate!`](@ref). A concrete type
supplies the hooks listed at the top of `src/nlc/nlc.jl`.
"""
abstract type NonlocalCorrelation{T} end

"""
    nonlocal_term(f)

The [`NonlocalCorrelation`](@ref) term the functional `f` asks for, or `nothing`. [`xc_evaluate!`](@ref)
evaluates the semilocal part of a functional only and ignores the term.
"""
nonlocal_term(::Any) = nothing

function _nlc_nparams end
function _nlc_point end
function _nlc_pair end

@inline _nlc_number_type(::NonlocalCorrelation{T}) where {T} = T
@inline _nlc_beta(::NonlocalCorrelation{T}) where {T} = zero(T)
@inline _nlc_scale(::NonlocalCorrelation{T}) where {T} = one(T)
@inline _nlc_density_threshold(t::NonlocalCorrelation) = t.density

@noinline _throw_nlc_order(k) =
    throw(ArgumentError(lazy"xc: a nonlocal correlation is available at orders 0 and 1, got Val($k)"))

# Whether the row sums leave out the diagonal term (a kernel singular at R = 0); a constant of the term
# type, so other terms keep the plain loop.
@inline _nlc_omit_diagonal(::NonlocalCorrelation) = false

# The term of an XC in the number type `S`: nothing stays nothing.
_nlc_in_number_type(::Nothing, ::Type) = nothing
_nlc_in_number_type(t::NonlocalCorrelation, ::Type{S}) where {S} = _with_number_type(t, S)

_nlc_order(::Val{0}) = 0
_nlc_order(::Val{1}) = 1
_nlc_order(::Val{K}) where {K} = _throw_nlc_order(K)

"""
    NLCWorkspace{T, P}

The per-point scratch of a nonlocal correlation evaluation with `P` parameters per point: the
coordinates, the charge q = w n and the parameters (and, after an order-1 prepare, their partials) of
the points above the density threshold, in plain vectors, and the map from the caller's points to
them. Built by [`nlc_workspace`](@ref), filled by [`nlc_prepare!`](@ref), read by
[`nlc_accumulate!`](@ref).
"""
mutable struct NLCWorkspace{T, P}
    x::Vector{T}
    y::Vector{T}
    z::Vector{T}
    q::Vector{T}
    n::Vector{T}
    p::NTuple{P, Vector{T}}
    dn::NTuple{P, Vector{T}}
    dg::NTuple{P, Vector{T}}
    acc::Vector{T}
    slot::Vector{Int}
    nkept::Int
    first::Int
    npoints::Int
    order::Int
end

"""
    nlc_workspace(term, npoints)

An [`NLCWorkspace`](@ref) for grids of up to `npoints` points.
"""
function nlc_workspace(term::NonlocalCorrelation{T}, npoints::Integer) where {T}
    npoints >= 0 || throw(ArgumentError(lazy"xc: npoints = $npoints is negative"))
    P = _nlc_nparams(term)
    vec() = Vector{T}(undef, npoints)
    return NLCWorkspace{T, P}(
        vec(), vec(), vec(), vec(), vec(),
        ntuple(_ -> vec(), Val(P)), ntuple(_ -> vec(), Val(P)), ntuple(_ -> vec(), Val(P)),
        Vector{T}(undef, (P + 1) * npoints), zeros(Int, npoints), 0, 1, 0, -1,
    )
end

# The caller's inputs. `r` is 3 × N (x, y, z in bohr), `w` has N weights; restricted `ρ` and `σ` are
# vectors, polarized 2 × N and 3 × N.
@noinline _throw_grid_rows(n) = throw(DimensionMismatch(lazy"xc: r must have 3 rows (x, y, z), got $n"))
@noinline _throw_grid_axes(a, b) = throw(DimensionMismatch(lazy"xc: the grid arrays must have the same points: $a vs $b"))

function _nlc_check_axes(r::AbstractMatrix, w::AbstractVector, ρ::AbstractArray, σ::AbstractArray)
    size(r, 1) == 3 || _throw_grid_rows(size(r, 1))
    _check_axes(ρ, σ)
    pts = axes(w, 1)
    axes(r, 2) == pts || _throw_grid_axes(axes(r, 2), pts)
    _points(ρ) == pts || _throw_grid_axes(_points(ρ), pts)
    _points(σ) == pts || _throw_grid_axes(_points(σ), pts)
    return pts
end

# Checks of one point's inputs; the messages are those of the semilocal functionals.
@inline function _nlc_check_point(ρ::AbstractVector, σ::AbstractVector, j)
    _check_nonnegative(ρ[j], :ρ)
    _check_nonnegative(σ[j], :σ)
    return nothing
end

@inline function _nlc_check_point(ρ::AbstractMatrix, σ::AbstractMatrix, j)
    i = first(axes(ρ, 1))
    s = first(axes(σ, 1))
    _check_nonnegative(ρ[i, j], :ρα)
    _check_nonnegative(ρ[i + 1, j], :ρβ)
    _check_nonnegative(σ[s, j], :σαα)
    _check_finite(σ[s + 1, j], :σαβ)
    _check_nonnegative(σ[s + 2, j], :σββ)
    # The bound and its type are those of the semilocal input check (`_check_inputs` in validate.jl).
    S = float(eltype(σ))
    aa, ab, bb = convert(S, σ[s, j]), convert(S, σ[s + 1, j]), convert(S, σ[s + 2, j])
    abs(ab) > sqrt(aa) * sqrt(bb) * (1 + 8 * eps(S)) &&
        _throw_input(lazy"xc: σαβ = $(σ[s + 1, j]) exceeds √(σαα·σββ) for σαα = $(σ[s, j]), σββ = $(σ[s + 2, j])")
    return nothing
end

# The total density and contracted gradient of point j in the type T. A polarized γ that rounds below
# zero for antiparallel gradients is 0.
@inline function _nlc_total(::Type{T}, ρ::AbstractVector, σ::AbstractVector, j) where {T}
    return convert(T, ρ[j]), convert(T, σ[j])
end

@inline function _nlc_total(::Type{T}, ρ::AbstractMatrix, σ::AbstractMatrix, j) where {T}
    i = first(axes(ρ, 1))
    s = first(axes(σ, 1))
    n = convert(T, ρ[i, j]) + convert(T, ρ[i + 1, j])
    g = _sigma_total(convert(T, σ[s, j]), convert(T, σ[s + 1, j]), convert(T, σ[s + 2, j]))
    return n, max(g, zero(T))
end

"""
    nlc_prepare!(ws, term, k, r, w, rho, sigma)

Check the grid and store the pointwise ingredients of the points above the density threshold of
`term` in the workspace `ws`, in the number type of `term`. `k` is `Val(0)` or `Val(1)`; the partials
of the parameters that order 1 needs are stored only for `Val(1)`. `r` is a 3 × N matrix of
coordinates (bohr), `w` the N quadrature weights (any sign), `rho` and `sigma` as [`xc_evaluate!`](@ref)
takes them: vectors restricted, 2 × N and 3 × N polarized, of the total density and of its contracted
gradient with σ = |∇n|² restricted, and n = ρα + ρβ and γ = σαα + 2σαβ + σββ polarized.

A point with a total density below the threshold of `term` takes no part in the sums, neither as an
outer nor as an inner point, and its outputs are exactly zero. Throws an `ArgumentError` with the
prefix `"xc: "` for a negative density or σ, a NaN or infinite input (coordinates and weights
included), a polarized |σαβ| beyond √(σαα σββ)(1 + 8 eps), or a grid larger than the workspace;
a `DimensionMismatch` for mismatched axes. Returns the number of kept points.
"""
function nlc_prepare!(ws::NLCWorkspace{T, P}, term::NonlocalCorrelation{T}, k::Val, r::AbstractMatrix, w::AbstractVector, ρ::AbstractArray, σ::AbstractArray) where {T, P}
    order = _nlc_order(k)
    pts = _nlc_check_axes(r, w, ρ, σ)
    length(pts) <= length(ws.slot) ||
        throw(ArgumentError(lazy"xc: the workspace holds $(length(ws.slot)) points, the grid has $(length(pts))"))
    row = first(axes(r, 1))
    for j in pts
        _check_finite(r[row, j], :x)
        _check_finite(r[row + 1, j], :y)
        _check_finite(r[row + 2, j], :z)
        _check_finite(w[j], :w)
        _nlc_check_point(ρ, σ, j)
    end
    ws.order = -1
    thr = convert(T, _nlc_density_threshold(term))
    kept = 0
    for j in pts
        t = j - first(pts) + 1
        n, g = _nlc_total(T, ρ, σ, j)
        if n < thr
            ws.slot[t] = 0
            continue
        end
        kept += 1
        ws.slot[t] = kept
        ws.x[kept] = convert(T, r[row, j])
        ws.y[kept] = convert(T, r[row + 1, j])
        ws.z[kept] = convert(T, r[row + 2, j])
        ws.q[kept] = convert(T, w[j]) * n
        ws.n[kept] = n
        _nlc_store_point!(ws, term, k, kept, n, g)
    end
    ws.nkept = kept
    ws.first = first(pts)
    ws.npoints = length(pts)
    ws.order = order
    return kept
end

@inline function _nlc_store_point!(ws::NLCWorkspace{T, P}, term, ::Val{0}, s, n, g) where {T, P}
    pt = _nlc_point(term, Val(0), n, g)
    ntuple(m -> _nlc_set!(ws.p[m], s, pt.p[m]), Val(P))
    return nothing
end

@inline _nlc_set!(v, s, x) = (v[s] = x; nothing)

@inline function _nlc_store_point!(ws::NLCWorkspace{T, P}, term, ::Val{1}, s, n, g) where {T, P}
    pt = _nlc_point(term, Val(1), n, g)
    ntuple(m -> _nlc_set!(ws.p[m], s, pt.p[m]), Val(P))
    ntuple(m -> _nlc_set!(ws.dn[m], s, pt.dn[m]), Val(P))
    ntuple(m -> _nlc_set!(ws.dg[m], s, pt.dg[m]), Val(P))
    return nothing
end

# The kept points as views of exactly `nkept` elements: `eachindex` over views of one length is the
# in-bounds index set of every array in the loop, so the loop carries no bounds check.
@inline function _nlc_views(ws::NLCWorkspace{T, P}) where {T, P}
    n = ws.nkept
    return view(ws.x, 1:n), view(ws.y, 1:n), view(ws.z, 1:n), view(ws.q, 1:n), ntuple(m -> view(ws.p[m], 1:n), Val(P))
end

@noinline _throw_loop_axes() = throw(DimensionMismatch("xc: the arrays of the pair loop differ in axes"))

# The common index range of the vectors of a pair loop, after checking that they share it: the check
# lets the compiler drop the bounds check of every access in the loop. It does what
# `eachindex(a, rest...)` does with an error path that has no variadic call, which TrimCheck and
# juliac --trim resolve.
@inline function _nlc_eachindex(a::AbstractVector, rest::AbstractVector...)
    ax = axes(a, 1)
    all(r -> axes(r, 1) == ax, rest) || _throw_loop_axes()
    return ax
end

# The row sums of point `s` (a kept index) over every kept point j, the diagonal included unless the term
# omits it. Each request returns the accumulators it needs: A at order 0, A and B at order 1.
@inline function _nlc_row(term, ::Val{0}, ws::NLCWorkspace{T, P}, s) where {T, P}
    xs, ys, zs, qs, ps = _nlc_views(ws)
    xi, yi, zi = xs[s], ys[s], zs[s]
    pi = ntuple(m -> ps[m][s], Val(P))
    A = zero(T)
    @simd for j in _nlc_eachindex(xs, ys, zs, qs, ps...)
        R2 = _nlc_square_distance(xi - xs[j], yi - ys[j], zi - zs[j])
        pj = ntuple(m -> ps[m][j], Val(P))
        v = _nlc_omit_diagonal(term) && j == s ? (; phi = zero(T)) : _nlc_pair(term, Val(0), R2, pi, pj)
        A += qs[j] * v.phi
    end
    return (; A)
end

@inline function _nlc_row(term, ::Val{1}, ws::NLCWorkspace{T, P}, s) where {T, P}
    xs, ys, zs, qs, ps = _nlc_views(ws)
    xi, yi, zi = xs[s], ys[s], zs[s]
    pi = ntuple(m -> ps[m][s], Val(P))
    A = zero(T)
    B = ntuple(_ -> zero(T), Val(P))
    @simd for j in _nlc_eachindex(xs, ys, zs, qs, ps...)
        R2 = _nlc_square_distance(xi - xs[j], yi - ys[j], zi - zs[j])
        pj = ntuple(m -> ps[m][j], Val(P))
        qj = qs[j]
        v = _nlc_omit_diagonal(term) && j == s ? (; phi = zero(T), dphi = ntuple(_ -> zero(T), Val(P))) : _nlc_pair(term, Val(1), R2, pi, pj)
        A += qj * v.phi
        B = _nlc_axpy(B, qj, v.dphi)
    end
    return (; A, B)
end

@inline _nlc_square_distance(dx, dy, dz) = muladd(dx, dx, muladd(dy, dy, dz * dz))

@inline _nlc_axpy(b::NTuple{N}, q, d::NTuple{N}) where {N} = map((bm, dm) -> bm + q * dm, b, d)

@inline _nlc_dot(a::NTuple{1}, b::NTuple{1}) = a[1] * b[1]
@inline _nlc_dot(a::NTuple{N}, b::NTuple{N}) where {N} = a[1] * b[1] + _nlc_dot(Base.tail(a), Base.tail(b))

@noinline _throw_unprepared() = throw(ArgumentError("xc: the workspace has not been prepared at this order"))
@noinline _throw_points(a, b) = throw(ArgumentError(lazy"xc: the points $a are outside the prepared grid $b"))
@noinline _throw_out_field(name) = throw(ArgumentError(lazy"xc: the output has no field $name"))

# The output arrays have the point axis of the prepared grid; polarized vrho and vsigma are 2 × N and
# 3 × N.
function _nlc_check_out(out::NamedTuple, ::Val{0}, ws)
    hasfield(typeof(out), :e) || _throw_out_field(:e)
    out.e isa AbstractVector || throw(ArgumentError("xc: the output e must be a vector"))
    _nlc_check_points(out.e, ws, 1)
    return nothing
end

function _nlc_check_out(out::NamedTuple, ::Val{1}, ws)
    _nlc_check_out(out, Val(0), ws)
    hasfield(typeof(out), :vrho) || _throw_out_field(:vrho)
    hasfield(typeof(out), :vsigma) || _throw_out_field(:vsigma)
    ndims(out.vrho) == ndims(out.vsigma) && ndims(out.vrho) in (1, 2) ||
        throw(ArgumentError("xc: vrho and vsigma must both be vectors (restricted) or both matrices (polarized)"))
    if ndims(out.vrho) == 2
        size(out.vrho, 1) == 2 || _throw_axes(lazy"xc: a polarized vrho has two rows (α, β), got $(size(out.vrho, 1))")
        size(out.vsigma, 1) == 3 || _throw_axes(lazy"xc: a polarized vsigma has three rows (αα, αβ, ββ), got $(size(out.vsigma, 1))")
    end
    _nlc_check_points(out.vrho, ws, ndims(out.vrho))
    _nlc_check_points(out.vsigma, ws, ndims(out.vsigma))
    return nothing
end

function _nlc_check_points(a::AbstractArray, ws, d)
    axes(a, d) == ws.first:(ws.first + ws.npoints - 1) ||
        _throw_grid_axes(axes(a, d), ws.first:(ws.first + ws.npoints - 1))
    return nothing
end

"""
    nlc_accumulate!(out, ws, term, k, points)

Fill the outputs for the outer points `points` (a unit range of the caller's point axis) from the
workspace `ws` prepared by [`nlc_prepare!`](@ref) at an order of at least `k`: `out.e` (energy per
volume, β n included) for `Val(0)`, and also `out.vrho` and `out.vsigma` for `Val(1)`, in the layout
of [`xc_evaluate!`](@ref): vectors restricted; polarized `vrho` 2 × N with equal rows and `vsigma`
3 × N with rows (F, 2F, F). Each outer point sums over every kept point, so the result for a point
does not depend on `points`, and calls over disjoint ranges may run concurrently: this reads `ws` and
writes only the entries of `points`. A dropped point's entries are exactly zero.
"""
function nlc_accumulate!(out::NamedTuple, ws::NLCWorkspace{T}, term::NonlocalCorrelation{T}, k::Val, points::AbstractUnitRange{<:Integer}) where {T}
    order = _nlc_order(k)
    ws.order >= order || _throw_unprepared()
    last_point = ws.first + ws.npoints - 1
    isempty(points) || (first(points) >= ws.first && last(points) <= last_point) ||
        _throw_points(points, ws.first:last_point)
    _nlc_check_out(out, k, ws)
    beta = _nlc_beta(term)
    scale = _nlc_scale(term)
    for i in points
        s = ws.slot[i - ws.first + 1]
        _nlc_store!(out, k, i, iszero(s) ? _nlc_zero_point(k, T) : _nlc_point_outputs(term, k, ws, s, beta, scale))
    end
    return nothing
end

@inline _nlc_zero_point(::Val{0}, ::Type{T}) where {T} = (; e = zero(T))
@inline _nlc_zero_point(::Val{1}, ::Type{T}) where {T} = (; e = zero(T), vrho = zero(T), vsigma = zero(T))

@inline function _nlc_point_outputs(term, k::Val{0}, ws, s, beta, scale)
    return _nlc_finish(ws, s, beta, scale, _nlc_row(term, k, ws, s).A)
end

@inline function _nlc_point_outputs(term, k::Val{1}, ws::NLCWorkspace{T, P}, s, beta, scale) where {T, P}
    row = _nlc_row(term, k, ws, s)
    return _nlc_finish(ws, s, beta, scale, row.A, row.B)
end

# The outputs of kept point `s` from its row sums `A` and `B` (before the scale).
@inline function _nlc_finish(ws::NLCWorkspace, s, beta, scale, A0)
    A = scale * A0
    return (; e = ws.n[s] * (beta + A / 2))
end

@inline function _nlc_finish(ws::NLCWorkspace{T, P}, s, beta, scale, A0, B0) where {T, P}
    A = scale * A0
    B = map(b -> scale * b, B0)
    n = ws.n[s]
    dn = ntuple(m -> ws.dn[m][s], Val(P))
    dg = ntuple(m -> ws.dg[m][s], Val(P))
    return (; e = n * (beta + A / 2), vrho = beta + A + n * _nlc_dot(dn, B), vsigma = n * _nlc_dot(dg, B))
end

@inline _nlc_store!(out, ::Val{0}, i, v) = (out.e[i] = v.e; nothing)

@inline function _nlc_store!(out, ::Val{1}, i, v)
    out.e[i] = v.e
    _nlc_store_potential!(out.vrho, out.vsigma, i, v.vrho, v.vsigma)
    return nothing
end

@inline function _nlc_store_potential!(vrho::AbstractVector, vsigma::AbstractVector, i, a, b)
    vrho[i] = a
    vsigma[i] = b
    return nothing
end

@inline function _nlc_store_potential!(vrho::AbstractMatrix, vsigma::AbstractMatrix, i, a, b)
    r = first(axes(vrho, 1))
    s = first(axes(vsigma, 1))
    vrho[r, i] = a
    vrho[r + 1, i] = a
    vsigma[s, i] = b
    vsigma[s + 1, i] = 2 * b
    vsigma[s + 2, i] = b
    return nothing
end

"""
    nlc_evaluate!(out, ws, term, k, r, w, rho, sigma) -> E

[`nlc_prepare!`](@ref) followed by [`nlc_accumulate!`](@ref) over every point; returns the energy
`E = Σ w_i e_i` over the points. No output may share memory with an input, or with another output
(an `ArgumentError`, as for [`xc_evaluate!`](@ref)).
"""
function nlc_evaluate!(out::NamedTuple, ws::NLCWorkspace{T}, term::NonlocalCorrelation{T}, k::Val, r::AbstractMatrix, w::AbstractVector, ρ::AbstractArray, σ::AbstractArray) where {T}
    _nlc_order(k)
    pts = _nlc_check_axes(r, w, ρ, σ)
    _check_views_in_bounds(out, r, w, ρ, σ)
    _check_no_overlap(_fields(out), (r, w, ρ, σ))
    nlc_prepare!(ws, term, k, r, w, ρ, σ)
    if _nlc_half_sum(term, k)
        _nlc_evaluate_half!(out, ws, term, k, pts)
    else
        nlc_accumulate!(out, ws, term, k, pts)
    end
    E = zero(T)
    for i in pts
        E += convert(T, w[i]) * convert(T, out.e[i])
    end
    return E
end

@inline _nlc_half_sum(::NonlocalCorrelation, ::Val) = false

# The kernel and, at order 1, its partials with respect to the parameters of the first and of the second point, for a pair function
# that is symmetric under exchange of its points; a term overrides order 1 to share work between the two.
@inline _nlc_pair_both(term, k::Val{0}, R2, pi, pj) = (; phi = _nlc_pair(term, k, R2, pi, pj).phi, dphi_i = (), dphi_j = ())
@inline function _nlc_pair_both(term, k::Val{1}, R2, pi, pj)
    a = _nlc_pair(term, k, R2, pi, pj)
    return (; phi = a.phi, dphi_i = a.dphi, dphi_j = _nlc_pair(term, k, R2, pj, pi).dphi)
end

# Inner points per block of the half sum: what a block reads and writes stays in the L1 cache.
const _NLC_HALF_BLOCK = 512

# The unscaled row sums A and, at order 1, B of every kept point with each unordered pair visited once: the pair
# (i, j) adds to row i and, by the symmetry of the kernel, to row j. The sums are left in `ws.acc`
# (A, then B(1), ..., B(P), each `nkept` long) and the diagonal is added once per row, unless the term
# omits it.
function _nlc_half_sums!(term, k::Val{K}, ws::NLCWorkspace{T, P}) where {K, T, P}
    n = ws.nkept
    xs, ys, zs, qs, ps = _nlc_views(ws)
    accs = ntuple(m -> view(ws.acc, ((m - 1) * n + 1):(m * n)), Val(K * P + 1))
    foreach(a -> fill!(a, zero(T)), accs)
    for j1 in 1:_NLC_HALF_BLOCK:n
        j2 = min(j1 + _NLC_HALF_BLOCK - 1, n)
        for i in 1:(j2 - 1)
            xi, yi, zi, qi = xs[i], ys[i], zs[i], qs[i]
            pi = ntuple(m -> ps[m][i], Val(P))
            A = zero(T)
            B = ntuple(_ -> zero(T), Val(K * P))
            # In bounds: every array is a view of exactly `n` elements and j ≤ n. The checks would cost a view of each array per row, about a
            # tenth of the time; the nightly tests run with `--check-bounds=yes`. `ivdep`: the arrays of the workspace do not overlap.
            @inbounds @simd ivdep for j in max(j1, i + 1):j2
                R2 = _nlc_square_distance(xi - xs[j], yi - ys[j], zi - zs[j])
                pj = map(p -> @inbounds(p[j]), ps)
                v = _nlc_pair_both(term, k, R2, pi, pj)
                qj = qs[j]
                A += qj * v.phi
                B = _nlc_axpy(B, qj, v.dphi_i)
                _nlc_add_row!(accs, j, qi, v.phi, v.dphi_j)
            end
            _nlc_add_row!(accs, i, one(T), A, B)
        end
    end
    _nlc_omit_diagonal(term) && return nothing
    for i in 1:n
        pi = ntuple(m -> ps[m][i], Val(P))
        d = _nlc_pair_both(term, k, zero(T), pi, pi)
        _nlc_add_row!(accs, i, qs[i], d.phi, d.dphi_i)
    end
    return nothing
end

# Adds `q` times the kernel and its partials to the sums of row `i`.
Base.@propagate_inbounds function _nlc_add_row!(accs, i, q, phi, dphi::Tuple)
    accs[1][i] += q * phi
    _nlc_add_partials!(Base.tail(accs), i, q, dphi)
    return nothing
end
Base.@propagate_inbounds _nlc_add_partials!(::Tuple{}, i, q, ::Tuple{}) = nothing
Base.@propagate_inbounds function _nlc_add_partials!(accs::Tuple, i, q, dphi::Tuple)
    accs[1][i] += q * dphi[1]
    return _nlc_add_partials!(Base.tail(accs), i, q, Base.tail(dphi))
end

# The outputs of kept point `s` from the sums that `_nlc_half_sums!` leaves in `ws.acc`.
@inline _nlc_half_outputs(ws::NLCWorkspace, ::Val{0}, s, beta, scale) = _nlc_finish(ws, s, beta, scale, ws.acc[s])
@inline _nlc_half_outputs(ws::NLCWorkspace{T, P}, ::Val{1}, s, beta, scale) where {T, P} =
    _nlc_finish(ws, s, beta, scale, ws.acc[s], ntuple(m -> ws.acc[m * ws.nkept + s], Val(P)))

function _nlc_evaluate_half!(out, ws::NLCWorkspace, term, k::Val, pts)
    _nlc_check_out(out, k, ws)
    _nlc_half_sums!(term, k, ws)
    beta = _nlc_beta(term)
    scale = _nlc_scale(term)
    for i in pts
        s = ws.slot[i - ws.first + 1]
        _nlc_store!(out, k, i, iszero(s) ? _nlc_zero_point(k, _nlc_number_type(term)) : _nlc_half_outputs(ws, k, s, beta, scale))
    end
    return nothing
end

nonlocal_term(xc::XC) = isnothing(xc.nlc) ? _terms_nonlocal(xc.terms) : xc.nlc
_terms_nonlocal(::Tuple{}) = nothing
function _terms_nonlocal(terms::Tuple)
    t = nonlocal_term(terms[1][2])
    return isnothing(t) ? _terms_nonlocal(Base.tail(terms)) : t
end
