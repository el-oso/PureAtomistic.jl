"""
    ReducedWorkspace{T}(natom, nrows)

The buffers of `_reduced_eigen!` for `natom` atoms and `nrows` constraint rows (three per frozen
atom, one for each other constraint): the positions, the rigid motions, the constraint rows, the
stacked columns whose span is removed, the eigensolver and three `3natom × 3natom` matrices.
The size of the reduced space is `nz`, set by each call. Throws an `ArgumentError` for a negative size.
"""
mutable struct ReducedWorkspace{T <: AbstractFloat}
    const natom::Int
    const nrows::Int
    const X::Matrix{T}
    const R::Matrix{T}
    const Bc::Matrix{T}
    const r::Vector{T}
    const C::Matrix{T}
    const eig::EigenWorkspace{T}
    const Z::Matrix{T}
    const W::Matrix{T}
    const P::Matrix{T}
    nz::Int
    function ReducedWorkspace{T}(natom, nrows) where {T}
        natom >= 0 && nrows >= 0 ||
            throw(ArgumentError(@msg("geometry: the reduction workspace needs sizes of at least 0, got natom = $(natom) and nrows = $(nrows)")))
        N = 3natom
        return new{T}(
            natom, nrows, zeros(T, 3, natom), zeros(T, N, 6), zeros(T, nrows, N), zeros(T, nrows), zeros(T, N, 6 + nrows),
            EigenWorkspace{T}(N), zeros(T, N, N), zeros(T, N, N), zeros(T, N, N), N,
        )
    end
end

# The bytes of a `ReducedWorkspace{T}(natom, nrows)`: the eigensolver's `A`, `B` and `V` and the
# matrices `Z`, `W` and `P` (six of `N × N`), the rigid motions and stacked columns, the constraint
# rows and the vectors of `N`.
_reduced_bytes(::Type{T}, natom::Int, nrows::Int) where {T} =
    sizeof(T) * (6 * (3natom)^2 + (3natom) * (12 + 2nrows) + nrows + 3natom * 4 + 3natom)

# The number of eigenvalues of `C Cᵀ` (ascending in `λ`) at most `N eps λ_max`: the dimension of the
# null space of the removed columns.
function _null_dimension(λ::AbstractVector{T}, N::Int) where {T}
    cutoff = N * eps(T) * last(λ)
    nz = 0
    for i in eachindex(λ)
        λ[i] <= cutoff && (nz += 1)
    end
    return nz
end

"""
    _reduced_eigen!(ws::ReducedWorkspace, H, X, m, cs) -> (b, V, Z)

Reduce the Cartesian Hessian `H` (`3N × 3N`, coordinate `3(a − 1) + k`) at the geometry `X`
(`3 × natom`, bohr) with the atomic masses `m` to the space orthogonal to the rigid motions and to the
rows of the constraints `cs`, and diagonalize it there. In the mass-weighted coordinates `q = M^½ x`
the removed columns are the three translations and three rotations (`√m` times their Cartesian
form; none when `cs` holds a frozen atom) and the constraint rows `M^(-½) Bcᵀ`. `Z` (`3N × nz`,
orthonormal columns) spans their orthogonal complement: the eigenvectors of `C Cᵀ` whose eigenvalue
is at most `3N eps λ_max`, so the rank, not a test of the geometry, counts five rigid motions of a
collinear molecule. `b` and `V` (`nz × nz`) are the eigenvalues, ascending, and eigenvectors of
`H_z = Zᵀ M^(-½) H M^(-½) Z`; the Cartesian displacement of a step `h_z` in the reduced space is
`M^(-½) Z h_z` and the gradient there `Zᵀ M^(-½) g`. The three results are views into `ws` and stay
valid until the next call. `H_z` is embedded in the leading block of a `3N × 3N` matrix whose other
diagonal entries lie above its spectrum, so the one eigensolver of `ws` serves every `nz`; the
leading `nz` eigenpairs are those of `H_z`. Allocates nothing. Throws a `DimensionMismatch` for
arguments that do not match `ws` and an `ArgumentError` for a mass that is not positive.
"""
function _reduced_eigen!(ws::ReducedWorkspace{T}, H::AbstractMatrix{T}, X::AbstractMatrix{T}, m::AbstractVector{T}, cs::AbstractVector{Constraint{T}}) where {T}
    n = ws.natom
    N = 3n
    nrows = _row_count(cs)
    (size(H) == (N, N) && size(X) == (3, n) && length(m) == n && nrows == ws.nrows) ||
        throw(DimensionMismatch(@msg("geometry: the reduction is for $(n) atoms and $(ws.nrows) constraint rows, got H of $(size(H, 1)) × $(size(H, 2)), X of $(size(X, 1)) × $(size(X, 2)), $(length(m)) masses and $(nrows) rows")))
    Base.require_one_based_indexing(H, m)
    for a in 1:n
        m[a] > 0 || throw(ArgumentError(@msg("geometry: the masses must be positive, got $(Float64(m[a])) for atom $(a)")))
    end
    for a in 1:n, k in 1:3
        ws.X[k, a] = X[firstindex(X, 1) + k - 1, firstindex(X, 2) + a - 1]
    end
    nr = any(c -> c.kind === FreezeAtom, cs) ? 0 : 6
    k = nr + nrows
    C = ws.C
    if nr > 0
        _rigid_motions!(ws.R, ws.X)
        for j in 1:6, a in 1:n, c in 1:3
            C[3 * (a - 1) + c, j] = sqrt(m[a]) * ws.R[3 * (a - 1) + c, j]
        end
    end
    if nrows > 0
        constraint_rows!(ws.Bc, ws.r, cs, ws.X)
        for l in 1:nrows, a in 1:n, c in 1:3
            C[3 * (a - 1) + c, nr + l] = ws.Bc[l, 3 * (a - 1) + c] / sqrt(m[a])
        end
    end
    eig = ws.eig
    if k == 0
        nz = N
        fill!(ws.Z, zero(T))
        for i in 1:N
            ws.Z[i, i] = one(T)
        end
    else
        Ck = view(C, :, 1:k)
        mul!(eig.B, Ck, Ck')
        symmetric_eigen!(eig.λ, eig.V, eig.B, eig)
        nz = _null_dimension(eig.λ, N)
        for j in 1:nz, i in 1:N
            ws.Z[i, j] = eig.V[i, j]
        end
    end
    ws.nz = nz
    Zk = view(ws.Z, :, 1:nz)
    Wk = view(ws.W, :, 1:nz)
    Pk = view(ws.P, :, 1:nz)
    for j in 1:nz, a in 1:n, c in 1:3
        Wk[3 * (a - 1) + c, j] = ws.Z[3 * (a - 1) + c, j] / sqrt(m[a])
    end
    mul!(Pk, H, Wk)
    for j in 1:nz, a in 1:n, c in 1:3
        Pk[3 * (a - 1) + c, j] /= sqrt(m[a])
    end
    B = eig.B
    fill!(B, zero(T))
    Hz = view(B, 1:nz, 1:nz)
    mul!(Hz, Zk', Pk)
    hmax = zero(T)
    for j in 1:nz, i in j:nz
        hmax = max(hmax, abs(Hz[i, j]))
    end
    pad = iszero(hmax) ? one(T) : 2 * nz * hmax
    for i in (nz + 1):N
        B[i, i] = pad
    end
    symmetric_eigen!(eig.λ, eig.V, B, eig)
    return view(eig.λ, 1:nz), view(eig.V, 1:nz, 1:nz), Zk
end
