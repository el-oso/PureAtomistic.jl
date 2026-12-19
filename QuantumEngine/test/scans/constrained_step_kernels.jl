# The direct-KKT arms of the constrained-step gate (`bench/geometry_qp/gate.jl`): the step
# `min ½ dᵀ H d + gᵀ d` subject to `C d = −r` as the solution of the symmetric indefinite system
#
#     [H  Cᵀ] [d]   [−g]
#     [C  0 ] [λ] = [−r]
#
# by an LU with partial pivoting (`kkt_lu_step` through `lu!`, `kkt_getrf_step!` through LAPACK with
# preallocated buffers) and by a Bunch–Kaufman factorization (`kkt_bk_step` through
# `bunchkaufman!`); the two that call the high-level factorizations allocate. The module depends on
# LinearAlgebra alone, so that the code-shape check of `test/codeshape_tests.jl` can load it.
module ConstrainedStepKernels

using LinearAlgebra: BlasInt, SingularException, Symmetric, bunchkaufman!, ldiv!, lu!
using LinearAlgebra.LAPACK: getrf!, getrs!
using StrictMode: @strict_function, @strict_policy

export KKTWorkspace, kkt_assemble!, kkt_getrf_step!, kkt_lu_step, kkt_bk_step

"""
    KKTWorkspace{T}(n, m)

The buffers of the KKT solve for `n` unknowns and `m` constraints: the `(n + m) × (n + m)` matrix
`K`, the right-hand side `rhs` and the LU pivot vector `ipiv`.
"""
struct KKTWorkspace{T <: AbstractFloat}
    n::Int
    m::Int
    K::Matrix{T}
    rhs::Vector{T}
    ipiv::Vector{BlasInt}
    KKTWorkspace{T}(n, m) where {T} = new{T}(n, m, zeros(T, n + m, n + m), zeros(T, n + m), zeros(BlasInt, n + m))
end

function _check(ws::KKTWorkspace, dx, H, g, C, r)
    Base.require_one_based_indexing(dx)
    length(dx) == ws.n || throw(DimensionMismatch("kkt: dx must have $(ws.n) entries, got $(length(dx))"))
    return _check_inputs(ws, H, g, C, r)
end

function _check_inputs(ws::KKTWorkspace, H, g, C, r)
    Base.require_one_based_indexing(H, g, C, r)
    n, m = ws.n, ws.m
    size(H) == (n, n) || throw(DimensionMismatch("kkt: H must be $n × $n, got $(size(H, 1)) × $(size(H, 2))"))
    size(C) == (m, n) || throw(DimensionMismatch("kkt: C must be $m × $n, got $(size(C, 1)) × $(size(C, 2))"))
    length(g) == n || throw(DimensionMismatch("kkt: g must have $n entries, got $(length(g))"))
    length(r) == m || throw(DimensionMismatch("kkt: r must have $m entries, got $(length(r))"))
    return nothing
end

"""
    kkt_rhs!(rhs, g, r) -> rhs

Write the right-hand side `[−g; −r]` of the KKT system into `rhs`.
"""
function kkt_rhs!(rhs::AbstractVector{T}, g::AbstractVector{T}, r::AbstractVector{T}) where {T}
    Base.require_one_based_indexing(rhs, g, r)
    n, m = length(g), length(r)
    length(rhs) == n + m || throw(DimensionMismatch("kkt: rhs must have $(n + m) entries, got $(length(rhs))"))
    for i in 1:n
        rhs[i] = -g[i]
    end
    for i in 1:m
        rhs[n + i] = -r[i]
    end
    return rhs
end

"""
    kkt_assemble!(ws, H, g, C, r) -> ws

Write the KKT matrix `[H Cᵀ; C 0]` and the right-hand side `[−g; −r]` into `ws`.
"""
function kkt_assemble!(ws::KKTWorkspace{T}, H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    _check_inputs(ws, H, g, C, r)
    n, m, K = ws.n, ws.m, ws.K
    for j in 1:n, i in 1:n
        K[i, j] = H[i, j]
    end
    for j in 1:n, i in 1:m
        c = C[i, j]
        K[n + i, j] = c
        K[j, n + i] = c
    end
    for j in 1:m, i in 1:m
        K[n + i, n + j] = zero(T)
    end
    kkt_rhs!(ws.rhs, g, r)
    return ws
end

"""
    kkt_getrf_step!(dx, ws, H, g, C, r) -> dx

The constrained step `dx` from the KKT system by the LAPACK LU (`getrf!`, `getrs!`) in the buffers
of `ws`, the factorization `kkt_lu_step` computes with `lu!` and its own pivot vector. Throws a
`SingularException` when `C` has dependent rows.
"""
function kkt_getrf_step!(dx::AbstractVector{T}, ws::KKTWorkspace{T}, H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    _check(ws, dx, H, g, C, r)
    kkt_assemble!(ws, H, g, C, r)
    info = getrf!(ws.K, ws.ipiv)[3]
    iszero(info) || throw(SingularException(info))
    getrs!('N', ws.K, ws.ipiv, ws.rhs)
    for i in 1:(ws.n)
        dx[i] = ws.rhs[i]
    end
    return dx
end

"""
    kkt_lu_step(dx, ws, H, g, C, r) -> dx

The constrained step `dx` from the KKT system by `lu!` of the matrix in `ws`. It allocates the
factorization.
"""
function kkt_lu_step(dx::AbstractVector{T}, ws::KKTWorkspace{T}, H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    _check(ws, dx, H, g, C, r)
    kkt_assemble!(ws, H, g, C, r)
    F = lu!(ws.K)
    ldiv!(F, ws.rhs)
    for i in 1:(ws.n)
        dx[i] = ws.rhs[i]
    end
    return dx
end

"""
    kkt_bk_step(dx, ws, H, g, C, r) -> dx

The constrained step `dx` from the KKT system by a Bunch–Kaufman factorization of the symmetric
matrix. It allocates the factorization's pivot vector.
"""
function kkt_bk_step(dx::AbstractVector{T}, ws::KKTWorkspace{T}, H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    _check(ws, dx, H, g, C, r)
    kkt_assemble!(ws, H, g, C, r)
    F = bunchkaufman!(Symmetric(ws.K, :L))
    ldiv!(F, ws.rhs)
    for i in 1:(ws.n)
        dx[i] = ws.rhs[i]
    end
    return dx
end

# A policy checks concrete signatures at load; these are the instantiations of the generic functions
# it checks.
@strict_function signatures = [
    (Vector{Float64}, Vector{Float64}, Vector{Float64}),
    (Vector{Float32}, Vector{Float32}, Vector{Float32}),
] kkt_rhs!
@strict_function signatures = [
    (KKTWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (KKTWorkspace{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] kkt_assemble!
@strict_function signatures = [
    (Vector{Float64}, KKTWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (Vector{Float32}, KKTWorkspace{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] kkt_getrf_step!
# The two that allocate (no `!`) are held to the type guarantees only.
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Vector{Float64}, KKTWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (Vector{Float32}, KKTWorkspace{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] kkt_lu_step
@strict_function guarantees = (:typestable, :noboxing) signatures = [
    (Vector{Float64}, KKTWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (Vector{Float32}, KKTWorkspace{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] kkt_bk_step
@strict_function signatures = [
    (KKTWorkspace{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (KKTWorkspace{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] _check
@strict_function signatures = [
    (KKTWorkspace{Float64}, Matrix{Float64}, Vector{Float64}, Matrix{Float64}, Vector{Float64}),
    (KKTWorkspace{Float32}, Matrix{Float32}, Vector{Float32}, Matrix{Float32}, Vector{Float32}),
] _check_inputs

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
