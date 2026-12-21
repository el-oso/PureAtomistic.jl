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
    fill!(Bc, zero(T))
    _rows_residuals!(Bc, r, cs, X)
    return Bc
end

# The entries of the constraint rows of `cs` at `X` that `_foreach_entry` visits into `Bc`, and the
# residuals into `r`; the other entries of `Bc` are left as they are.
function _rows_residuals!(Bc::AbstractMatrix{T}, r::AbstractVector{T}, cs::AbstractVector{Constraint{T}}, X::AbstractMatrix{T}) where {T}
    row = 1
    for c in cs
        if c.kind === FreezeAtom
            a = c.atoms[1]
            for k in 1:3
                Bc[row + k - 1, 3 * (a - 1) + k] = one(T)
                r[row + k - 1] = X[k, a] - c.position[k]
            end
            row += 3
        elseif c.kind === FreezeBond
            r[row] = _stretch_entries!(Bc, row, c.atoms[1], c.atoms[2], X) - c.target
            row += 1
        elseif c.kind === FreezeAngle
            r[row] = _bend_entries!(Bc, row, c.atoms[1], c.atoms[2], c.atoms[3], X) - c.target
            row += 1
        else
            p = _primitive(c)
            r[row] = _difference(p, _primitive_entries!(Bc, row, p, X), c.target)
            row += 1
        end
    end
    return nothing
end

# The entries of the B-matrix row of `p` at `X` in row `row` of `Bc`, in the columns of its atoms
# only (the row of `_bmatrix_row!` without the zeros), and the value of `p`. Stretches and bends take
# the closed-form derivatives (Wilson, Decius and Cross, Molecular Vibrations, 1955, ch. 4), which
# share their intermediate products with the value; `_bmatrix_row!` (forward-mode automatic differentiation) is their test oracle. Torsions
# take the series form.
function _primitive_entries!(Bc::AbstractMatrix{T}, row::Int, p::Primitive, X::AbstractMatrix{T}) where {T}
    i, j, k, l = p.i, p.j, p.k, p.l
    p.kind === Stretch && return _stretch_entries!(Bc, row, i, j, X)
    p.kind === Bend && return _bend_entries!(Bc, row, i, j, k, X)
    v = _seed(
        Val(12), (
            X[1, i], X[2, i], X[3, i], X[1, j], X[2, j], X[3, j],
            X[1, k], X[2, k], X[3, k], X[1, l], X[2, l], X[3, l],
        )
    )
    f = _torsion((v[1], v[2], v[3]), (v[4], v[5], v[6]), (v[7], v[8], v[9]), (v[10], v[11], v[12]))
    _set_entries!(Bc, row, f, (i, j, k, l), Val(12))
    return _value(p, X)
end

# Row `row` of `Bc` and the columns of `atoms` in it, and those atoms in `X`, lie within the arrays
# (both one-based), which the entry writers below index without further checks.
function _check_entries(Bc::AbstractMatrix, row::Int, X::AbstractMatrix, atoms::NTuple{N, Int}) where {N}
    Base.require_one_based_indexing(Bc, X)
    ok = 1 <= row <= size(Bc, 1) && size(X, 1) == 3
    for a in atoms
        ok &= 1 <= a <= size(X, 2) && 3a <= size(Bc, 2)
    end
    ok || throw(DimensionMismatch(@msg("geometry: a constraint row or atom lies outside Bc of $(size(Bc, 1)) × $(size(Bc, 2)) or X of $(size(X, 2)) atoms")))
    return nothing
end

# The derivatives of the distance |p_i − p_j|, ±(p_i − p_j) / |p_i − p_j|, and the distance.
function _stretch_entries!(Bc::AbstractMatrix{T}, row::Int, i::Int, j::Int, X::AbstractMatrix{T}) where {T}
    _check_entries(Bc, row, X, (i, j))
    @inbounds d = _sub(_point(X, i), _point(X, j))
    q = sqrt(_dot(d, d))
    s = inv(q)
    @inbounds for t in 1:3
        Bc[row, 3 * (i - 1) + t] = d[t] * s
        Bc[row, 3 * (j - 1) + t] = -d[t] * s
    end
    return q
end

# The derivatives of the angle θ at the vertex j between u = p_i − p_j and v = p_k − p_j, and θ:
# ∂θ/∂u = ((u·v) u / |u|² − v) / |u × v|, ∂θ/∂v likewise with u and v exchanged, and
# ∂θ/∂p_j = −∂θ/∂u − ∂θ/∂v.
function _bend_entries!(Bc::AbstractMatrix{T}, row::Int, i::Int, j::Int, k::Int, X::AbstractMatrix{T}) where {T}
    _check_entries(Bc, row, X, (i, j, k))
    @inbounds pj = _point(X, j)
    @inbounds u = _sub(_point(X, i), pj)
    @inbounds v = _sub(_point(X, k), pj)
    c = _cross(u, v)
    sc = sqrt(_dot(c, c))
    uv = _dot(u, v)
    uu, vv = _dot(u, u), _dot(v, v)
    # One division: w = 1 / |u × v|, a = (u·v) w / |u|², b = (u·v) w / |v|².
    q = inv(uu * vv * sc)
    w = uu * vv * q
    a = uv * vv * q
    b = uv * uu * q
    @inbounds for t in 1:3
        du = a * u[t] - w * v[t]
        dv = b * v[t] - w * u[t]
        Bc[row, 3 * (i - 1) + t] = du
        Bc[row, 3 * (k - 1) + t] = dv
        Bc[row, 3 * (j - 1) + t] = -du - dv
    end
    return _atan2(sc, uv)
end

# The first derivatives of the series `f` of the `N = 3 length(atoms)` coordinates of `atoms` into
# row `row` of `Bc`, in the columns of those atoms.
function _set_entries!(Bc::AbstractMatrix{T}, row::Int, f, atoms::NTuple{n, Int}, ::Val{N}) where {T, n, N}
    d = derivatives(f, ntuple(_ -> one(T), Val(N)))
    for m in 1:N
        Bc[row, 3 * (atoms[(m - 1) ÷ 3 + 1] - 1) + (m - 1) % 3 + 1] = d[m + 1]
    end
    return nothing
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
It is the step of an optimizer that does not hold `H⁻¹`: [`RICOptimizer`](@ref), whose `H` is
`P H_q P + h (I − P)` with a projector `P` that does not commute with `H_q`, so that its inverse
needs a factorization of its own. An optimizer that holds a positive definite `H⁻¹` takes the same
step by [`range_space_step!`](@ref). Throws an `ArgumentError` when the KKT matrix is singular
(dependent constraints) and a `DimensionMismatch` for arrays other than those of `ws`.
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
    RangeSpaceWorkspace{T}(n, m; memory_limit_bytes = 2^31)

The buffers of [`range_space_step!`](@ref) for `n` unknowns and `m` constraint rows: `W = H⁻¹ Bcᵀ`
(`n × m`), the Schur complement `Bc H⁻¹ Bcᵀ` (`m × m`), `H⁻¹ g`, the multipliers and the columns of
each constraint row that can be nonzero. Throws an `ArgumentError` for a negative size and when the
buffers would exceed `memory_limit_bytes`.
"""
struct RangeSpaceWorkspace{T <: AbstractFloat}
    n::Int
    m::Int
    W::Matrix{T}
    S::Matrix{T}
    u::Vector{T}
    λ::Vector{T}
    cols::Matrix{Int}
    ncol::Vector{Int}
    function RangeSpaceWorkspace{T}(n, m; memory_limit_bytes::Int = 2^31) where {T}
        n >= 0 && m >= 0 ||
            throw(ArgumentError(@msg("geometry: the range-space step needs sizes of at least 0, got n = $(n) and m = $(m)")))
        _check_memory("the range-space step", _range_space_bytes(T, n, m), memory_limit_bytes)
        return new{T}(n, m, zeros(T, n, m), zeros(T, m, m), zeros(T, n), zeros(T, m), zeros(Int, MAX_ROW_COLUMNS, m), zeros(Int, m))
    end
end

# The most columns a constraint row can have nonzero: the twelve coordinates of a dihedral's atoms.
const MAX_ROW_COLUMNS = 12

# The bytes of a `RangeSpaceWorkspace{T}(n, m)`.
_range_space_bytes(::Type{T}, n::Int, m::Int) where {T} = sizeof(T) * (n * m + m^2 + n + m) + sizeof(Int) * (MAX_ROW_COLUMNS + 1) * m

"""
    range_space_step!(dx, ws::RangeSpaceWorkspace, Hinv, g, cs, Bc, r) -> dx

The step of [`constrained_step!`](@ref), `dx = argmin ½ dᵀ H d + gᵀ d` subject to `Bc d = −r`, from
the inverse Hessian `Hinv` (symmetric positive definite) instead of `H`, for the rows `Bc` and
residuals `r` of the constraints `cs` ([`constraint_rows!`](@ref)): the solution of the KKT system
`[H Bcᵀ; Bc 0] [d; λ] = [−g; −r]` as `(Bc H⁻¹ Bcᵀ) λ = r − Bc H⁻¹ g` by an `L D Lᵀ` factorization of
the `m × m` Schur complement, then `d = −H⁻¹ (g + Bcᵀ λ)`. The products with `Bc` read only the
entries on the atoms of each constraint; `Bc` holds the rows of `cs` (zero elsewhere). Throws an `ArgumentError` when the
Schur complement is not positive definite (dependent constraints) and a `DimensionMismatch` for
arrays other than those of `ws`.
"""
function range_space_step!(dx::AbstractVector{T}, ws::RangeSpaceWorkspace{T}, Hinv::AbstractMatrix{T}, g::AbstractVector{T}, cs::AbstractVector{Constraint{T}}, Bc::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    Base.require_one_based_indexing(dx, Hinv, g, Bc, r)
    n, m = ws.n, ws.m
    length(dx) == n && size(Hinv) == (n, n) && length(g) == n && size(Bc) == (m, n) && length(r) == m && _row_count(cs) == m ||
        throw(DimensionMismatch(@msg("geometry: the range-space step of the workspace is for n = $(n) and m = $(m), got dx of $(length(dx)), Hinv of $(size(Hinv, 1)) × $(size(Hinv, 2)), g of $(length(g)), Bc of $(size(Bc, 1)) × $(size(Bc, 2)), r of $(length(r)) and $(_row_count(cs)) constraint rows")))
    W, S, u, λ, cols, ncol = ws.W, ws.S, ws.u, ws.λ, ws.cols, ws.ncol
    _check_workspace(ws)
    _row_columns!(cols, ncol, cs, n)
    # The loops below index within the sizes checked above and the columns `_row_columns!` checked.
    # BLAS's call overhead dominates below about 16 rows; above, its kernel is faster.
    n <= 16 ? _matvec!(u, Hinv, g) : mul!(u, Hinv, g)
    # W = H⁻¹ Bcᵀ; `Hinv` is symmetric, so its column `c` is its row `c`.
    @inbounds for i in 1:m
        for k in 1:n
            W[k, i] = zero(T)
        end
        for t in 1:ncol[i]
            c = cols[t, i]
            b = Bc[i, c]
            for k in 1:n
                W[k, i] += Hinv[k, c] * b
            end
        end
    end
    # The lower triangle of S = Bc W, and λ = r − Bc u.
    @inbounds for i in 1:m
        λi = r[i]
        for t in 1:ncol[i]
            c = cols[t, i]
            λi -= Bc[i, c] * u[c]
        end
        λ[i] = λi
        for j in 1:i
            s = zero(T)
            for t in 1:ncol[i]
                c = cols[t, i]
                s += Bc[i, c] * W[c, j]
            end
            S[i, j] = s
        end
    end
    _cholesky_solve!(S, λ, "the constrained step")
    # dx = −(u + W λ).
    @inbounds for k in 1:n
        s = u[k]
        for j in 1:m
            s += W[k, j] * λ[j]
        end
        dx[k] = -s
    end
    return dx
end

# `u = H g` for a square `H` and vectors of its size.
function _matvec!(u::AbstractVector{T}, H::AbstractMatrix{T}, g::AbstractVector{T}) where {T}
    Base.require_one_based_indexing(u, H, g)
    n = length(u)
    size(H) == (n, n) && length(g) == n ||
        throw(DimensionMismatch(@msg("geometry: a product of H of $(size(H, 1)) × $(size(H, 2)) and g of $(length(g)) into u of $(n)")))
    @inbounds for k in 1:n
        u[k] = H[k, 1] * g[1]
    end
    @inbounds for j in 2:n
        gj = g[j]
        for k in 1:n
            u[k] += H[k, j] * gj
        end
    end
    return u
end

# The sizes of the buffers of `ws` agree with its `n` and `m`.
function _check_workspace(ws::RangeSpaceWorkspace)
    n, m = ws.n, ws.m
    size(ws.W) == (n, m) && size(ws.S) == (m, m) && length(ws.u) == n && length(ws.λ) == m && size(ws.cols) == (MAX_ROW_COLUMNS, m) && length(ws.ncol) == m ||
        throw(DimensionMismatch(@msg("geometry: the buffers of the range-space workspace do not match its n = $(n) and m = $(m)")))
    return nothing
end

# The columns of the constraint rows of `cs` (in the layout of `constraint_rows!`) that are not zero
# by construction, row `i`'s in `cols[1:ncol[i], i]`: the coordinates of the atoms of each
# constraint, and for each of the three rows of a frozen atom its own coordinate. Throws a
# `DimensionMismatch` for a column outside `1:ncolumns`, an atom the geometry does not have.
function _row_columns!(cols::Matrix{Int}, ncol::Vector{Int}, cs::AbstractVector{<:Constraint}, ncolumns::Int)
    m = _row_count(cs)
    size(cols) == (MAX_ROW_COLUMNS, m) && length(ncol) == m ||
        throw(DimensionMismatch(@msg("geometry: the column lists of $(size(cols, 2)) rows do not match the $(m) constraint rows")))
    row = 0
    for c in cs
        na = _atom_count(c.kind)
        for s in 1:na
            a = c.atoms[s]
            1 <= a && 3a <= ncolumns ||
                throw(DimensionMismatch(@msg("geometry: constraint atom $(a) is outside the $(ncolumns ÷ 3) atoms of the geometry")))
        end
        for s in 2:na, t in 1:(s - 1)
            c.atoms[s] == c.atoms[t] &&
                throw(ArgumentError(@msg("geometry: a constraint names atom $(c.atoms[s]) twice")))
        end
        if c.kind === FreezeAtom
            for k in 1:3
                cols[1, row + k] = 3 * (c.atoms[1] - 1) + k
                ncol[row + k] = 1
            end
            row += 3
        else
            row += 1
            for s in 1:na, k in 1:3
                cols[3 * (s - 1) + k, row] = 3 * (c.atoms[s] - 1) + k
            end
            ncol[row] = 3 * na
        end
    end
    return nothing
end

# Solve `A x = b` in place of `b` for a symmetric positive definite `A`, given by its lower triangle,
# by its factorization `L D Lᵀ` (`L` unit lower triangular), which overwrites the lower triangle of
# `A` with the reciprocals of `D` on the diagonal. Throws an `ArgumentError` naming `what` when a
# pivot falls to `m eps` of the largest diagonal entry or below: a singular matrix rounded away from
# an exact zero.
function _cholesky_solve!(A::Matrix{T}, b::Vector{T}, what::String) where {T}
    m = length(b)
    size(A) == (m, m) || throw(DimensionMismatch(@msg("geometry: $(what) of $(size(A, 1)) × $(size(A, 2)) does not match $(m) entries")))
    amax = zero(T)
    for j in 1:m
        amax = max(amax, A[j, j])
    end
    pivot_floor = m * eps(T) * amax
    # Right-looking: column `j` of `L` and the pivot `D[j]`, then the update of the trailing lower
    # triangle. No square roots: each column takes one division.
    @inbounds for j in 1:m
        d = A[j, j]
        d > pivot_floor || throw(ArgumentError(@msg("geometry: $(what) is singular: the constraints are dependent")))
        rd = inv(d)
        A[j, j] = rd
        for k in (j + 1):m
            a = A[k, j] * rd
            for i in k:m
                A[i, k] -= A[i, j] * a
            end
        end
        for k in (j + 1):m
            A[k, j] *= rd
        end
    end
    @inbounds for i in 1:m
        s = b[i]
        for k in 1:(i - 1)
            s -= A[i, k] * b[k]
        end
        b[i] = s
    end
    @inbounds for i in m:-1:1
        s = b[i] * A[i, i]
        for k in (i + 1):m
            s -= A[k, i] * b[k]
        end
        b[i] = s
    end
    return b
end

"""
    ConstraintWorkspace{T}(natom, m; memory_limit_bytes = 2^31)

The buffers of [`restore_constraints!`](@ref) for `m` constraint rows over `natom` atoms: the rows
`Bc` (`m × 3natom`) and residuals `r`, the matrix `Bc Bcᵀ`, the multipliers and the columns of
each constraint row that can be nonzero. Throws an `ArgumentError` for a negative size and when the
buffers would exceed `memory_limit_bytes`.
"""
struct ConstraintWorkspace{T <: AbstractFloat}
    natom::Int
    m::Int
    Bc::Matrix{T}
    r::Vector{T}
    A::Matrix{T}
    λ::Vector{T}
    cols::Matrix{Int}
    ncol::Vector{Int}
    function ConstraintWorkspace{T}(natom, m; memory_limit_bytes::Int = 2^31) where {T}
        natom >= 0 && m >= 0 ||
            throw(ArgumentError(@msg("geometry: the constraint workspace needs sizes of at least 0, got natom = $(natom) and m = $(m)")))
        _check_memory("the constraint workspace", _constraint_bytes(T, natom, m), memory_limit_bytes)
        return new{T}(
            natom, m, zeros(T, m, 3natom), zeros(T, m), zeros(T, m, m), zeros(T, m),
            zeros(Int, MAX_ROW_COLUMNS, m), zeros(Int, m)
        )
    end
end

# The bytes of a `ConstraintWorkspace{T}(natom, m)`.
_constraint_bytes(::Type{T}, natom::Int, m::Int) where {T} =
    sizeof(T) * (3natom * m + m^2 + 2m) + sizeof(Int) * (MAX_ROW_COLUMNS + 1) * m

function _check_constraints(ws::ConstraintWorkspace, cs::AbstractVector{<:Constraint}, X::AbstractMatrix)
    m = _row_count(cs)
    m == ws.m && size(X) == (3, ws.natom) && size(ws.Bc) == (m, 3ws.natom) && length(ws.r) == m && size(ws.A) == (m, m) &&
        length(ws.λ) == m && size(ws.cols) == (MAX_ROW_COLUMNS, m) && length(ws.ncol) == m ||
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

# `ws.λ = (Bc Bcᵀ)⁻¹ v` for the rows `ws.Bc`, whose nonzero columns `ws.cols` lists.
function _gram_solve!(ws::ConstraintWorkspace{T}, v::Vector{T}) where {T}
    Bc, A, cols, ncol = ws.Bc, ws.A, ws.cols, ws.ncol
    # The lower triangle of Bc Bcᵀ, within the sizes `_check_constraints` checked and the columns
    # `_row_columns!` checked.
    @inbounds for i in 1:(ws.m)
        for j in i:(ws.m)
            s = zero(T)
            for t in 1:ncol[i]
                c = cols[t, i]
                s += Bc[i, c] * Bc[j, c]
            end
            A[j, i] = s
        end
    end
    copyto!(ws.λ, v)
    _cholesky_solve!(A, ws.λ, "the Gram matrix of the constraint rows")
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
    Bc, cols, ncol = ws.Bc, ws.cols, ws.ncol
    fill!(Bc, zero(T))
    _row_columns!(cols, ncol, cs, size(Bc, 2))
    for iter in 0:maxiter
        _rows_residuals!(Bc, ws.r, cs, X)
        _satisfied(ws.r, cs, T(tol)) && return true
        iter == maxiter && break
        λ = _gram_solve!(ws, ws.r)
        # X −= Bcᵀ λ over the columns that can be nonzero; a column is X's linear index.
        @inbounds for i in 1:(ws.m), t in 1:ncol[i]
            c = cols[t, i]
            X[c] -= Bc[i, c] * λ[i]
        end
    end
    return false
end

# Remove from the gradient `G` (`3 × natom`) its component along the constraint rows at `X`:
# `g ← g − Bcᵀ (Bc Bcᵀ)⁻¹ Bc g`, which zeroes the gradient of a frozen atom.
function _project_gradient!(G::Matrix{T}, cs::AbstractVector{Constraint{T}}, ws::ConstraintWorkspace{T}, X::Matrix{T}) where {T}
    iszero(ws.m) && return G
    Bc, r, cols, ncol = ws.Bc, ws.r, ws.cols, ws.ncol
    constraint_rows!(Bc, r, cs, X)
    _row_columns!(cols, ncol, cs, size(Bc, 2))
    for i in 1:(ws.m)
        s = zero(T)
        for t in 1:ncol[i]
            c = cols[t, i]
            s += Bc[i, c] * G[c]
        end
        r[i] = s
    end
    λ = _gram_solve!(ws, r)
    for i in 1:(ws.m), t in 1:ncol[i]
        c = cols[t, i]
        G[c] -= Bc[i, c] * λ[i]
    end
    return G
end
