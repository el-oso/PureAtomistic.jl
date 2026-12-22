# Davidson's method for the lowest eigenpairs of a real symmetric operator known by its products,
# with the diagonal of the operator as the preconditioner.

"""
    products!(AV::AbstractMatrix, op, V::AbstractMatrix) -> AV

The symmetric operator `op` of [`davidson`](@ref) times every column of `V`, into the columns of `AV`.
An operator type adds one method, which forms all the columns it is given together. The methods for a
[`StabilityWorkspace`](@ref) and a [`ROHFStabilityWorkspace`](@ref) apply
[`orbital_hessian_product!`](@ref) to each column.
"""
function products! end

"""
    davidson(op, diagonal::Vector{T}, nroots::Int; tol, max_products = 200, limit) -> (values, vectors, residuals, products)

The `nroots` lowest eigenpairs of the real symmetric operator `op`, given by its products
([`products!`](@ref)) and by (an approximation of) its `diagonal`, whose length is the dimension `m`
of the space: the `values`, ascending, the unit `vectors` (one column per value), the norms
`residuals` of `Av − λv`, and the number of `products` taken.

The start is the unit vector at each of the `nroots + 4` smallest diagonal entries (fewer in a small space or
subspace) and at most two pseudo-random vectors of fixed seeds, which touch every symmetry block. Each iteration diagonalizes
the projected matrix and adds, per root whose residual is above `tol`, the residual divided entry by
entry by `λ − d_k` (a divisor below `√eps(T)` in size takes that size with its sign), orthogonalized
twice against the subspace and kept when at least `1e-3` of its norm remains (else the residual
itself, under the same rule). The products of all vectors added by one iteration are one call of
`products!`. The subspace holds at most `limit` vectors (raised to `nroots + 6`, and at most `m`; the
default is `max(8 nroots, 2 nroots + 64)`); when it is full it restarts from its lowest Ritz vectors.
The iteration stops when every residual is within `tol`, or when the subspace spans the whole space.

Throws an `ArgumentError` when `nroots` is not in `1:m`, `tol` is not finite and positive or
`max_products` is below 1, and a `NumericalError` when more than `max_products` products would be
needed or no new direction remains.
"""
function davidson(
        op, diagonal::Vector{T}, nroots::Int; tol::T, max_products::Int = 200,
        limit::Int = _max_subspace(length(diagonal), nroots),
    ) where {T <: AbstractFloat}
    d = diagonal
    m = length(d)
    1 <= nroots <= m || throw(ArgumentError(@msg("scf: davidson needs nroots in 1:$(m), the dimension of the space, got $(nroots)")))
    (isfinite(tol) && tol > 0) || throw(ArgumentError(@msg("scf: davidson needs a finite positive tol, got $(Float64(tol))")))
    max_products >= 1 || throw(ArgumentError(@msg("scf: davidson needs max_products ≥ 1, got $(max_products)")))
    maxsub = min(m, max(limit, nroots + 6))
    nkeep = _kept_vectors(maxsub, nroots)
    V, k = _seed_subspace(d, nroots, maxsub)
    AV = zeros(T, m, maxsub)
    products = _product!(op, AV, V, 1:k, 0, max_products)
    x, res, Vtmp, AVtmp = zeros(T, m), zeros(T, m), zeros(T, m, nkeep), zeros(T, m, nkeep)
    residuals = zeros(T, nroots)
    guard = sqrt(eps(T))
    local θ, Y
    while true
        θ, Y = _ritz(V, AV, k)
        converged = true
        added = 0
        for root in 1:nroots
            _residual!(x, res, V, AV, Y, θ[root], k, root)
            residuals[root] = norm(res)
            residuals[root] <= tol && continue
            converged = false
            k + added < maxsub || continue
            for i in eachindex(res, d, x)
                δ = θ[root] - d[i]
                x[i] = res[i] / (abs(δ) < guard ? copysign(guard, δ) : δ)
            end
            if _append!(V, k + added, x) || _append!(V, k + added, res)
                added += 1
            end
        end
        (converged || k == m) && break
        if iszero(added)
            k < maxsub && throw(NumericalError(@msg("davidson: no new direction after $(products) products, largest residual $(Float64(maximum(residuals)))")))
            # The subspace is full: restart from the `nkeep` lowest Ritz vectors.
            mul!(Vtmp, view(V, :, 1:k), view(Y, :, 1:nkeep))
            mul!(AVtmp, view(AV, :, 1:k), view(Y, :, 1:nkeep))
            copyto!(view(V, :, 1:nkeep), Vtmp)
            copyto!(view(AV, :, 1:nkeep), AVtmp)
            k = nkeep
            continue
        end
        products = _product!(op, AV, V, (k + 1):(k + added), products, max_products)
        k += added
    end
    return θ[1:nroots], view(V, :, 1:k) * view(Y, :, 1:nroots), residuals, products
end

# A subspace for the `nroots` lowest roots of an operator of diagonal `d`, `length(d) × maxsub`, with its seeds in the first columns, and
# their number: orthonormal vectors, the unit vectors at the smallest diagonal entries and two pseudo-random vectors of fixed
# seeds. A unit vector lies in one symmetry block of the operator; a random vector touches every block with generic
# weights, so a low root in a block holding no unit seed is still reached.
function _seed_subspace(d::Vector{T}, nroots::Int, maxsub::Int) where {T}
    m = length(d)
    V = zeros(T, m, maxsub)
    order = sortperm(d)
    k = max(0, min(m, nroots + 4, maxsub - 2))
    for c in 1:k
        V[order[c], c] = one(T)
    end
    x = zeros(T, m)
    for seed in (0x5eed0001, 0x5eed0002)
        k < maxsub && _append!(V, k, _random_fill!(x, UInt64(seed))) && (k += 1)
    end
    return V, k
end

# The products of the columns `cols` of `V` into the same columns of `AV`; throws past `max_products`.
function _product!(op, AV::Matrix, V::Matrix, cols::UnitRange{Int}, products::Int, max_products::Int)
    products + length(cols) <= max_products || _davidson_error(op, max_products)
    products!(view(AV, :, cols), op, view(V, :, cols))
    return products + length(cols)
end

# The error of an iteration that needs more than `max_products` products; an operator type whose caller
# names the limit differently adds a method.
@noinline _davidson_error(op, max_products::Int) =
    throw(NumericalError(@msg("davidson: not converged within max_products = $(max_products)")))

# The subspace limit of Davidson's method for `nroots` roots in a space of dimension `m`: a product
# costs far more than the orthogonalization of a vector, and the lowest roots of a large system sit in
# a dense cluster that a long subspace resolves in fewer products. `limit` below `nroots + 6` is raised
# to it, so that a restart leaves room for new vectors.
_max_subspace(m::Int, nroots::Int) = min(m, max(8nroots, 2nroots + 64))

# The Ritz vectors a restart keeps: the roots and a few more, half the subspace at most.
_kept_vectors(maxsub::Int, nroots::Int) = max(nroots, min(2nroots + 8, maxsub ÷ 2))

# Fills `x` with numbers in [-1, 1) from the SplitMix64 sequence of `seed`; a fixed seed keeps the
# iteration deterministic.
function _random_fill!(x::Vector{T}, seed::UInt64) where {T}
    s = seed
    for i in eachindex(x)
        s += 0x9e3779b97f4a7c15
        z = s
        z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
        z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
        z ⊻= z >> 31
        x[i] = T(2 * ((z >> 11) * 0x1p-53) - 1)
    end
    return x
end

# The eigenvalues and eigenvectors of the projected matrix `Vᵀ AV` of the first `k` columns,
# symmetrized.
function _ritz(V::Matrix{T}, AV::Matrix{T}, k::Int) where {T}
    A = transpose(view(V, :, 1:k)) * view(AV, :, 1:k)
    for j in 1:k, i in (j + 1):k
        a = (A[i, j] + A[j, i]) / 2
        A[i, j] = a
        A[j, i] = a
    end
    E = eigen(Symmetric(A))
    return E.values, E.vectors
end

# The Ritz vector `x` of `root` and its residual `AV y − θ V y`.
function _residual!(x::Vector{T}, res::Vector{T}, V::Matrix{T}, AV::Matrix{T}, Y::Matrix{T}, θ::T, k::Int, root::Int) where {T}
    y = view(Y, :, root)
    mul!(x, view(V, :, 1:k), y)
    mul!(res, view(AV, :, 1:k), y)
    for i in eachindex(res, x)
        res[i] -= θ * x[i]
    end
    return nothing
end

# `x` normalized, orthogonalized twice against the first `k` columns of `V`, into column `k + 1`
# when at least 1e-3 of its norm remains; returns whether it was added. `x` is left unchanged.
function _append!(V::Matrix{T}, k::Int, x::Vector{T}) where {T}
    v = view(V, :, k + 1)
    nx = norm(x)
    (isfinite(nx) && nx > 0) || return false
    for i in eachindex(v, x)
        v[i] = x[i] / nx
    end
    for _ in 1:2, c in 1:k
        u = view(V, :, c)
        p = dot(u, v)
        for i in eachindex(v, u)
            v[i] -= p * u[i]
        end
    end
    nv = norm(v)
    if nv < T(1.0e-3)
        fill!(v, zero(T))
        return false
    end
    for i in eachindex(v)
        v[i] /= nv
    end
    return true
end
