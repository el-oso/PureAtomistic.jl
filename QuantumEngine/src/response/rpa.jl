# The full linear response, (A − B)(A + B)|X + Y⟩ = ω²|X + Y⟩, in a subspace shared by X + Y and X − Y.
#
# With R = X + Y and L = X − Y the equations are (A + B) R = ω L and (A − B) L = ω R, and the states are
# normalized by RᵀL = ‖X‖² − ‖Y‖² = 1. In an orthonormal basis b, M⁺ = bᵀ(A + B)b and M⁻ = bᵀ(A − B)b = C Cᵀ, the
# symmetric matrix Cᵀ M⁺ C has the eigenvalues ω² with unit eigenvectors z, and R = b C z / √ω,
# L = b C⁻ᵀ z √ω. The residuals (A + B) R − ω L and (A − B) L − ω R, divided by ω − (ε_a − ε_i), extend b.

@noinline _unstable_error(matrix::String) = throw(
    NumericalError(@msg("response: $(matrix) of the linear response has an eigenvalue that is not positive: the self-consistent field result is unstable, so the full linear response has no real excitation energies there; see `stability`, or use method = :tda"))
)

# The `n` lowest states of the small problem: `ω` and the coefficients of `R` and `L`, one column each.
function _paired_states(Mp::Matrix{T}, Mm::Matrix{T}, n::Int) where {T}
    F = cholesky(Symmetric((Mm .+ transpose(Mm)) ./ 2); check = false)
    issuccess(F) || _unstable_error("A − B")
    C = Matrix(F.L)
    S = transpose(C) * Mp * C
    E = eigen(Symmetric((S .+ transpose(S)) ./ 2), 1:n)
    E.values[1] > 0 || _unstable_error("A + B")
    ω = sqrt.(E.values)
    R, L = C * E.vectors, UpperTriangular(transpose(C)) \ E.vectors
    for k in 1:n, i in axes(R, 1)
        R[i, k] /= sqrt(ω[k])
        L[i, k] *= sqrt(ω[k])
    end
    return ω, R, L
end

# The `n` lowest states by the dense matrices.
function _dense_paired(op::ResponseOperator{T}, n::Int) where {T}
    m = length(op.diagonal)
    Mp, Mm = zeros(T, m, m), zeros(T, m, m)
    products!(Mp, Mm, op, Matrix{T}(I, m, m))
    return _paired_states(Mp, Mm, n)
end

# The `n` lowest states by the paired subspace iteration, both residual norms of each at most `tol`, with at
# most `max_products` products. The subspace holds at most `limit` vectors, and at least `4n + 2`: both vectors of each state after a
# restart, and as many new directions.
function _paired_davidson(op::ResponseOperator{T}, n::Int, tol::T, max_products::Int, limit::Int = max(_max_subspace(length(op.diagonal), n), 4n + 8)) where {T}
    d = op.diagonal
    m = length(d)
    maxsub = min(m, max(limit, 4n + 2))
    b, k = _seed_subspace(d, n, maxsub)
    P, M = zeros(T, m, maxsub), zeros(T, m, maxsub)
    products = _paired_products!(P, M, op, b, 1:k, 0, max_products)
    guard = sqrt(eps(T))
    x = zeros(T, m)
    ω, R, L = zeros(T, n), zeros(T, m, n), zeros(T, m, n)
    converged = false
    while !converged
        bk, Pk, Mk = view(b, :, 1:k), view(P, :, 1:k), view(M, :, 1:k)
        ω, r, l = _paired_states(transpose(bk) * Pk, transpose(bk) * Mk, n)
        mul!(R, bk, r)
        mul!(L, bk, l)
        resR, resL = Pk * r - L * Diagonal(ω), Mk * l - R * Diagonal(ω)
        worst = zero(T)
        for s in 1:n
            worst = max(worst, norm(view(resR, :, s)), norm(view(resL, :, s)))
        end
        converged = worst <= tol || k == m
        converged && continue
        added = 0
        for s in 1:n, res in (resR, resL)
            q = view(res, :, s)
            (norm(q) <= tol || k + added == maxsub) && continue
            for i in eachindex(x, q, d)
                δ = ω[s] - d[i]
                x[i] = q[i] / (abs(δ) < guard ? copysign(guard, δ) : δ)
            end
            (_append!(b, k + added, x) || _append!(b, k + added, Vector(q))) && (added += 1)
        end
        if iszero(added)
            k < maxsub && throw(NumericalError(@msg("response: no new direction after $(products) products, largest residual $(Float64(worst))")))
            # The subspace is full: restart from the space of both vectors of the states.
            Z = _orthonormal_combinations(r, l)
            for A in (b, P, M)
                A[:, axes(Z, 2)] = A[:, 1:k] * Z
            end
            k = size(Z, 2)
            continue
        end
        products = _paired_products!(P, M, op, b, (k + 1):(k + added), products, max_products)
        k += added
    end
    return ω, R, L
end

# An orthonormal basis of the columns of `r` and `l` together.
function _orthonormal_combinations(r::Matrix{T}, l::Matrix{T}) where {T}
    Z = zeros(T, size(r, 1), size(r, 2) + size(l, 2))
    k = 0
    for c in axes(r, 2)
        _append!(Z, k, r[:, c]) && (k += 1)
        _append!(Z, k, l[:, c]) && (k += 1)
    end
    return Z[:, 1:k]
end

# The products of the columns `cols` of `b` into the same columns of `P` and `M`.
function _paired_products!(P::Matrix, M::Matrix, op::ResponseOperator, b::Matrix, cols::UnitRange{Int}, products::Int, max_products::Int)
    products + length(cols) <= max_products ||
        throw(NumericalError(@msg("response: not converged within $(max_products) products; raise max_iter")))
    products!(view(P, :, cols), view(M, :, cols), op, view(b, :, cols))
    return products + length(cols)
end
