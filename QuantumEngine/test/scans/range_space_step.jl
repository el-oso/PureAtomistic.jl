# The range-space form of the constrained quasi-Newton step: for a symmetric positive definite
# inverse Hessian `Hinv` the step `min ½ dᵀ H d + gᵀ d` subject to `C d = −r` is
#
#     (C H⁻¹ Cᵀ) λ = r − C H⁻¹ g,    d = −H⁻¹ (g + Cᵀ λ),
#
# the solution of the KKT system `[H Cᵀ; C 0] [d; λ] = [−g; −r]`, with an `m × m` Cholesky
# factorization in place of a factorization of the `(n + m)²` KKT matrix. The products with `C` skip
# its zero entries: a constraint row has at most twelve nonzeros. The module depends on nothing but
# StrictMode, so that the code-shape check of `test/codeshape_tests.jl` can load it.
module RangeSpaceStep

using StrictMode: @strict_policy

export RangeSpaceWorkspace, range_space_step!

"""
    RangeSpaceWorkspace{T}(n, m)

The buffers of `range_space_step!` for `n` unknowns and `m` constraints: `W = H⁻¹ Cᵀ` (`n × m`), the
Schur complement `S = C W` (`m × m`), `u = H⁻¹ g` and the multipliers `λ`.
"""
struct RangeSpaceWorkspace{T <: AbstractFloat}
    n::Int
    m::Int
    W::Matrix{T}
    S::Matrix{T}
    u::Vector{T}
    λ::Vector{T}
    RangeSpaceWorkspace{T}(n, m) where {T} = new{T}(n, m, zeros(T, n, m), zeros(T, m, m), zeros(T, n), zeros(T, m))
end

"""
    range_space_step!(dx, ws, Hinv, g, C, r) -> dx

The step `dx = argmin ½ dᵀ H d + gᵀ d` subject to `C d = −r` from the inverse Hessian `Hinv`
(symmetric positive definite) and `C` of full row rank. Throws an `ArgumentError` when the Schur
complement `C H⁻¹ Cᵀ` is not positive definite (dependent constraints).
"""
function range_space_step!(dx::AbstractVector{T}, ws::RangeSpaceWorkspace{T}, Hinv::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    Base.require_one_based_indexing(dx, Hinv, g, C, r)
    n, m = ws.n, ws.m
    length(dx) == n && size(Hinv) == (n, n) && length(g) == n && size(C) == (m, n) && length(r) == m ||
        throw(DimensionMismatch("range space: the workspace is for n = $(n) and m = $(m)"))
    W, S, u, λ = ws.W, ws.S, ws.u, ws.λ
    # u = H⁻¹ g.
    fill!(u, zero(T))
    for j in 1:n
        scaled_add!(u, g[j], view(Hinv, :, j))
    end
    # W = H⁻¹ Cᵀ; `Hinv` is symmetric, so column `col` of it is row `col`.
    fill!(W, zero(T))
    for i in 1:m, col in 1:n
        c = C[i, col]
        iszero(c) && continue
        scaled_add!(view(W, :, i), c, view(Hinv, :, col))
    end
    # S = C W and λ = r − C u.
    fill!(S, zero(T))
    for i in 1:m
        λi = r[i]
        for col in 1:n
            c = C[i, col]
            iszero(c) && continue
            λi -= c * u[col]
            for j in 1:m
                S[i, j] += c * W[col, j]
            end
        end
        λ[i] = λi
    end
    cholesky_solve!(S, λ)
    # dx = −(u + W λ).
    for i in 1:n
        dx[i] = -u[i]
    end
    for j in 1:m
        scaled_add!(dx, -λ[j], view(W, :, j))
    end
    return dx
end

"""
    scaled_add!(y, a, x) -> y

`y += a x`.
"""
function scaled_add!(y::AbstractVector{T}, a::T, x::AbstractVector{T}) where {T}
    for k in eachindex(y, x)
        y[k] += x[k] * a
    end
    return y
end

"""
    cholesky_solve!(A, b) -> b

Solve `A x = b` in place of `b` for a symmetric positive definite `A` (its lower triangle is read
and overwritten by the Cholesky factor). Throws an `ArgumentError` when a pivot falls to `m eps`
of the largest diagonal entry or below.
"""
function cholesky_solve!(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T}
    m = length(b)
    amax = zero(T)
    for j in 1:m
        amax = max(amax, A[j, j])
    end
    floor = m * eps(T) * amax
    for j in 1:m
        d = A[j, j]
        for k in 1:(j - 1)
            d -= A[j, k]^2
        end
        d > floor || throw(ArgumentError("range space: the Schur complement is not positive definite: the constraints are dependent"))
        l = sqrt(d)
        A[j, j] = l
        for i in (j + 1):m
            s = A[i, j]
            for k in 1:(j - 1)
                s -= A[i, k] * A[j, k]
            end
            A[i, j] = s / l
        end
    end
    for i in 1:m
        s = b[i]
        for k in 1:(i - 1)
            s -= A[i, k] * b[k]
        end
        b[i] = s / A[i, i]
    end
    for i in m:-1:1
        s = b[i]
        for k in (i + 1):m
            s -= A[k, i] * b[k]
        end
        b[i] = s / A[i, i]
    end
    return b
end

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
