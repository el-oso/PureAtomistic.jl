"""
    Constraint{T}(kind, atoms, target, position)
    Constraint(c::Input.Constraint, mol::Molecule)

A geometric constraint of a minimization, of kind `FreezeAtom`, `FreezeBond`, `FreezeAngle` or
`FreezeDihedral` (`Input.ConstraintKind`) on the 1-based `atoms` (one, two, three with the vertex
second, or four; unused slots 0). `target` is the value held, bohr for a bond and radians for an
angle or a dihedral; `position` is the position held by a frozen atom (bohr) and zero for the
other kinds. The form from the input takes the value of `mol` where the input's target is
`nothing`, and for a frozen atom its position in `mol`. Throws an `ArgumentError` for an atom
index outside `mol` or an atom named twice.
"""
struct Constraint{T <: AbstractFloat}
    kind::ConstraintKind
    atoms::NTuple{4, Int}
    target::T
    position::SVector{3, T}
    Constraint{T}(kind, atoms, target, position) where {T} = new{T}(kind, atoms, target, position)
end

_atom_count(kind::ConstraintKind) =
    kind === FreezeAtom ? 1 : kind === FreezeBond ? 2 : kind === FreezeAngle ? 3 : 4

# The number of rows of a constraint: three unit rows for a frozen atom, one for the others.
_row_count(c::Constraint) = c.kind === FreezeAtom ? 3 : 1

function _row_count(cs::AbstractVector{<:Constraint})
    m = 0
    for c in cs
        m += _row_count(c)
    end
    return m
end

# The primitive whose value a bond, angle or dihedral constraint holds.
function _primitive(c::Constraint)
    i, j, k, l = c.atoms
    c.kind === FreezeBond && return Primitive(Stretch, i, j, 0, 0)
    c.kind === FreezeAngle && return Primitive(Bend, i, j, k, 0)
    return Primitive(Torsion, i, j, k, l)
end

function Constraint(c::Input.Constraint, mol::Molecule{T}) where {T}
    X = _coordinates(mol)
    n = size(X, 2)
    k = _atom_count(c.kind)
    for s in 1:k
        a = c.atoms[s]
        1 <= a <= n || throw(ArgumentError(@msg("geometry: constraint atom $(a) is outside the molecule of $(n) atoms")))
        for t in 1:(s - 1)
            c.atoms[t] == a && throw(ArgumentError(@msg("geometry: a constraint names atom $(a) twice")))
        end
    end
    if c.kind === FreezeAtom
        a = c.atoms[1]
        return Constraint{T}(c.kind, c.atoms, zero(T), SVector{3, T}(X[1, a], X[2, a], X[3, a]))
    end
    held = Constraint{T}(c.kind, c.atoms, zero(T), zero(SVector{3, T}))
    target = isnothing(c.target) ? _value(_primitive(held), X) : T(c.target)
    return Constraint{T}(c.kind, c.atoms, target, zero(SVector{3, T}))
end

"""
    constraint_rows!(Bc, r, cs, X) -> Bc

Write the constraint rows of the constraints `cs` at the geometry `X` (`3 × natom`, bohr) into `Bc`
(`m × 3natom`, `m` three per frozen atom and one per other constraint, in the order of `cs`) and
their residuals into `r`: for a frozen atom the three unit rows of its coordinates and the residual
`x − position`, for the others the B-matrix row of the primitive and the residual `q(X) − target`,
a dihedral's wrapped into (−π, π]. Throws a `DimensionMismatch` for arrays of other sizes.
"""
function constraint_rows!(Bc::AbstractMatrix{T}, r::AbstractVector{T}, cs::AbstractVector{Constraint{T}}, X::AbstractMatrix{T}) where {T}
    Base.require_one_based_indexing(Bc, r, X)
    m = _row_count(cs)
    n = size(X, 2)
    size(X, 1) == 3 && size(Bc) == (m, 3n) && length(r) == m ||
        throw(DimensionMismatch(@msg("geometry: the constraint rows of $(m) rows over $(n) atoms need Bc of $(m) × $(3n) and r of $(m), got $(size(Bc, 1)) × $(size(Bc, 2)) and $(length(r))")))
    row = 1
    for c in cs
        row = _constraint_row!(Bc, r, row, c, X)
    end
    return Bc
end

# The rows of one constraint from row `row` on; returns the next free row.
function _constraint_row!(Bc::AbstractMatrix{T}, r::AbstractVector{T}, row::Int, c::Constraint{T}, X::AbstractMatrix{T}) where {T}
    if c.kind === FreezeAtom
        a = c.atoms[1]
        for k in 1:3
            for col in axes(Bc, 2)
                Bc[row + k - 1, col] = zero(T)
            end
            Bc[row + k - 1, 3 * (a - 1) + k] = one(T)
            r[row + k - 1] = X[k, a] - c.position[k]
        end
        return row + 3
    end
    p = _primitive(c)
    _bmatrix_row!(Bc, row, p, X)
    r[row] = _difference(p, _value(p, X), c.target)
    return row + 1
end

"""
    ConstrainedStepWorkspace{T}(n, m; memory_limit_bytes = 2^31)

The buffers of [`constrained_step!`](@ref) for `n` unknowns and `m` constraints: the
`(n + m) × (n + m)` KKT matrix, its right-hand side and the pivots of its LU factorization. Throws an
`ArgumentError` for a negative size and when the buffers would exceed `memory_limit_bytes`.
"""
struct ConstrainedStepWorkspace{T <: AbstractFloat}
    n::Int
    m::Int
    K::Matrix{T}
    rhs::Vector{T}
    ipiv::Vector{BlasInt}
    function ConstrainedStepWorkspace{T}(n, m; memory_limit_bytes::Int = 2^31) where {T}
        n >= 0 && m >= 0 ||
            throw(ArgumentError(@msg("geometry: the constrained step needs sizes of at least 0, got n = $(n) and m = $(m)")))
        _check_memory("the constrained step", _step_bytes(T, n, m), memory_limit_bytes)
        return new{T}(n, m, zeros(T, n + m, n + m), zeros(T, n + m), zeros(BlasInt, n + m))
    end
end

# The bytes of a `ConstrainedStepWorkspace{T}(n, m)`: the KKT matrix, its right-hand side and pivots.
_step_bytes(::Type{T}, n::Int, m::Int) where {T} = sizeof(T) * ((n + m)^2 + n + m) + sizeof(BlasInt) * (n + m)

function _check_step(ws::ConstrainedStepWorkspace, dx::AbstractVector, H::AbstractMatrix, g::AbstractVector, C::AbstractMatrix, r::AbstractVector)
    Base.require_one_based_indexing(dx, H, g, C, r)
    n, m = ws.n, ws.m
    length(dx) == n && size(H) == (n, n) && length(g) == n && size(C) == (m, n) && length(r) == m ||
        throw(DimensionMismatch(@msg("geometry: the constrained step of the workspace is for n = $(n) and m = $(m), got dx of $(length(dx)), H of $(size(H, 1)) × $(size(H, 2)), g of $(length(g)), C of $(size(C, 1)) × $(size(C, 2)) and r of $(length(r))")))
    return nothing
end

"""
    constrained_step!(dx, ws::ConstrainedStepWorkspace, H, g, C, r) -> dx

The step `dx = argmin ½ dᵀ H d + gᵀ d` subject to `C d = −r`, for `H` symmetric and positive definite
on the null space of `C` and `C` of full row rank: the solution of the KKT system
`[H Cᵀ; C 0] [d; λ] = [−g; −r]` by an LU factorization with partial pivoting in the buffers of `ws`.
Throws an `ArgumentError` when the KKT matrix is singular (dependent constraints) and a
`DimensionMismatch` for arrays other than those of `ws`.
"""
function constrained_step!(dx::AbstractVector{T}, ws::ConstrainedStepWorkspace{T}, H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    _check_step(ws, dx, H, g, C, r)
    n, m, K = ws.n, ws.m, ws.K
    for j in 1:n, i in 1:n
        K[i, j] = H[i, j]
    end
    for j in 1:n, i in 1:m
        K[n + i, j] = C[i, j]
        K[j, n + i] = C[i, j]
    end
    for j in 1:m, i in 1:m
        K[n + i, n + j] = zero(T)
    end
    for i in 1:n
        ws.rhs[i] = -g[i]
    end
    for i in 1:m
        ws.rhs[n + i] = -r[i]
    end
    _lu_solve!(K, ws.ipiv, ws.rhs, "the constrained step")
    for i in 1:n
        dx[i] = ws.rhs[i]
    end
    return dx
end

# Solve `A x = b` in place of `b` by LAPACK's LU with partial pivoting, overwriting `A`. Throws an
# `ArgumentError` naming `what` when `A` is singular.
function _lu_solve!(A::Matrix{T}, ipiv::Vector{BlasInt}, b::Vector{T}, what::String) where {T}
    isempty(b) && return b
    info = getrf!(A, ipiv)[3]
    # A pivot below `n eps` of the largest is a singular matrix rounded away from an exact zero.
    umax, umin = zero(T), typemax(T)
    for i in axes(A, 1)
        u = abs(A[i, i])
        umax, umin = max(umax, u), min(umin, u)
    end
    iszero(info) && umin > size(A, 1) * eps(T) * umax ||
        throw(ArgumentError(@msg("geometry: $(what) is singular: the constraints are dependent")))
    getrs!('N', A, ipiv, b)
    return b
end

"""
    constrained_step(H, g, C, r) -> Vector

The step of [`constrained_step!`](@ref) in a new vector, with a new workspace.
"""
function constrained_step(H::AbstractMatrix{T}, g::AbstractVector{T}, C::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    dx = zeros(T, length(g))
    return constrained_step!(dx, ConstrainedStepWorkspace{T}(length(g), length(r)), H, g, C, r)
end

"""
    ConstraintWorkspace{T}(natom, m; memory_limit_bytes = 2^31)

The buffers of [`restore_constraints!`](@ref) for `m` constraint rows over `natom` atoms: the rows
`Bc` (`m × 3natom`) and residuals `r`, the matrix `Bc Bcᵀ` and the pivots of its LU factorization,
the multipliers and the Cartesian displacement. Throws an `ArgumentError` for a negative size and
when the buffers would exceed `memory_limit_bytes`.
"""
struct ConstraintWorkspace{T <: AbstractFloat}
    natom::Int
    m::Int
    Bc::Matrix{T}
    r::Vector{T}
    A::Matrix{T}
    ipiv::Vector{BlasInt}
    λ::Vector{T}
    dx::Vector{T}
    function ConstraintWorkspace{T}(natom, m; memory_limit_bytes::Int = 2^31) where {T}
        natom >= 0 && m >= 0 ||
            throw(ArgumentError(@msg("geometry: the constraint workspace needs sizes of at least 0, got natom = $(natom) and m = $(m)")))
        _check_memory("the constraint workspace", _constraint_bytes(T, natom, m), memory_limit_bytes)
        return new{T}(natom, m, zeros(T, m, 3natom), zeros(T, m), zeros(T, m, m), zeros(BlasInt, m), zeros(T, m), zeros(T, 3natom))
    end
end

# The bytes of a `ConstraintWorkspace{T}(natom, m)`.
_constraint_bytes(::Type{T}, natom::Int, m::Int) where {T} = sizeof(T) * (3natom * m + m^2 + 2m + 3natom) + sizeof(BlasInt) * m

function _check_constraints(ws::ConstraintWorkspace, cs::AbstractVector{<:Constraint}, X::AbstractMatrix)
    m = _row_count(cs)
    m == ws.m && size(X) == (3, ws.natom) ||
        throw(DimensionMismatch(@msg("geometry: the constraint workspace is for $(ws.m) rows over $(ws.natom) atoms, got $(m) rows and X of $(size(X, 1)) × $(size(X, 2))")))
    return nothing
end

# Whether every residual of `cs` in `r` is within `tol (1 + |held value|)`.
function _satisfied(r::Vector{T}, cs::AbstractVector{Constraint{T}}, tol::T) where {T}
    row = 1
    for c in cs
        if c.kind === FreezeAtom
            for k in 1:3
                abs(r[row + k - 1]) <= tol * (1 + abs(c.position[k])) || return false
            end
            row += 3
        else
            abs(r[row]) <= tol * (1 + abs(c.target)) || return false
            row += 1
        end
    end
    return true
end

# `ws.λ = (Bc Bcᵀ)⁻¹ v` for the rows `ws.Bc`.
function _gram_solve!(ws::ConstraintWorkspace{T}, v::Vector{T}) where {T}
    mul!(ws.A, ws.Bc, ws.Bc')
    copyto!(ws.λ, v)
    _lu_solve!(ws.A, ws.ipiv, ws.λ, "the Gram matrix of the constraint rows")
    return ws.λ
end

"""
    restore_constraints!(X, cs, ws::ConstraintWorkspace; maxiter = 20, tol = 100eps(T)) -> Bool

Move the geometry `X` (`3 × natom`, bohr) onto the constraints `cs` by the Newton iteration
`Δx = −Bcᵀ (Bc Bcᵀ)⁻¹ r` of [`constraint_rows!`](@ref), the smallest Cartesian displacement that
removes the residuals to first order. Returns whether every residual fell within
`tol (1 + |held value|)` within `maxiter` iterations; `X` holds the last iterate either way. Throws
an `ArgumentError` for dependent constraints and a `DimensionMismatch` for arrays other than those
of `ws`.
"""
function restore_constraints!(X::AbstractMatrix{T}, cs::AbstractVector{Constraint{T}}, ws::ConstraintWorkspace{T}; maxiter::Int = 20, tol::Real = 100 * eps(T)) where {T}
    Base.require_one_based_indexing(X)
    _check_constraints(ws, cs, X)
    iszero(ws.m) && return true
    for iter in 0:maxiter
        constraint_rows!(ws.Bc, ws.r, cs, X)
        _satisfied(ws.r, cs, T(tol)) && return true
        iter == maxiter && break
        _gram_solve!(ws, ws.r)
        mul!(ws.dx, ws.Bc', ws.λ)
        for a in 1:(ws.natom), k in 1:3
            X[k, a] -= ws.dx[3 * (a - 1) + k]
        end
    end
    return false
end

# Remove from the gradient `G` (`3 × natom`) its component along the constraint rows at `X`:
# `g ← g − Bcᵀ (Bc Bcᵀ)⁻¹ Bc g`, which zeroes the gradient of a frozen atom.
function _project_gradient!(G::Matrix{T}, cs::AbstractVector{Constraint{T}}, ws::ConstraintWorkspace{T}, X::Matrix{T}) where {T}
    iszero(ws.m) && return G
    constraint_rows!(ws.Bc, ws.r, cs, X)
    for a in 1:(ws.natom), k in 1:3
        ws.dx[3 * (a - 1) + k] = G[k, a]
    end
    mul!(ws.r, ws.Bc, ws.dx)
    _gram_solve!(ws, ws.r)
    mul!(ws.dx, ws.Bc', ws.λ)
    for a in 1:(ws.natom), k in 1:3
        G[k, a] -= ws.dx[3 * (a - 1) + k]
    end
    return G
end
