"""
    PrimitiveKind

The kind of a [`Primitive`](@ref): `Stretch` (a bond length), `Bend` (a bond angle) or `Torsion` (a
dihedral angle).
"""
@enum PrimitiveKind Stretch Bend Torsion

"""
    Primitive(kind, i, j, k, l)

One redundant internal coordinate over the atoms `i`, `j`, `k` and `l` (indices into the atoms of
the molecule; unused indices are 0). A `Stretch` is the distance `i`–`j`, a `Bend` the angle `i`–`j`–`k`
at the vertex `j`, and a `Torsion` the dihedral angle of the chain `i`–`j`–`k`–`l`.
"""
struct Primitive
    kind::PrimitiveKind
    i::Int
    j::Int
    k::Int
    l::Int
end

"""
    RedundantInternals{T}

The redundant internal coordinates of a molecule at one geometry: the `primitives`, their values
`q` (bohr for a stretch, radians for the others), the B-matrix `B` (`nq × 3N`, `∂q/∂x`), the
pseudo-inverse `Ginv` (`nq × nq`) of `G = B Bᵀ` and `Binv = Bᵀ Ginv` (`3N × nq`, the pseudo-inverse
of `B`), the rank of `G` and whether the molecule is `linear`. The remaining fields are scratch of [`ginverse!`](@ref) and
[`back_transform!`](@ref). Build one with [`internals`](@ref).
"""
mutable struct RedundantInternals{T <: AbstractFloat}
    const primitives::Vector{Primitive}
    const natom::Int
    const q::Vector{T}
    const B::Matrix{T}
    const Ginv::Matrix{T}
    const Binv::Matrix{T}
    rank::Int
    linear::Bool
    const eig::EigenWorkspace{T}
    const Bw::Matrix{T}
    const Ginvw::Matrix{T}
    const Binvw::Matrix{T}
    const target::Vector{T}
    const qw::Vector{T}
    const r::Vector{T}
    const dx::Vector{T}
    function RedundantInternals{T}(primitives, natom) where {T}
        nq = length(primitives)
        nc = 3natom
        # The eleven arrays that are not the eigensolver's share one zeroed block.
        mem = Memory{T}(undef, 2nq + 4 * nc * nq + 2 * nq^2 + 2nq + nc + 1)
        fill!(mem, zero(T))
        o1 = 1
        o2 = o1 + nq
        o3 = o2 + nq * nc
        o4 = o3 + nq^2
        o5 = o4 + nc * nq
        o6 = o5 + nq * nc
        o7 = o6 + nq^2
        o8 = o7 + nc * nq
        o9 = o8 + nq
        o10 = o9 + nq
        o11 = o10 + nq
        return new{T}(
            primitives, natom, _carve(mem, o1, nq), _carve(mem, o2, nq, nc), _carve(mem, o3, nq, nq), _carve(mem, o4, nc, nq), 0, false,
            EigenWorkspace{T}(nq), _carve(mem, o5, nq, nc), _carve(mem, o6, nq, nq), _carve(mem, o7, nc, nq),
            _carve(mem, o8, nq), _carve(mem, o9, nq), _carve(mem, o10, nq), _carve(mem, o11, nc),
        )
    end
end

# The vector of length `n`, or the matrix of size `m × n`, that starts at entry `offset` of `mem`;
# arrays carved from disjoint ranges of one `Memory` do not alias.
_carve(mem::Memory{T}, offset::Int, n::Int) where {T} = Base.wrap(Array, memoryref(mem, offset), (n,))
_carve(mem::Memory{T}, offset::Int, m::Int, n::Int) where {T} = Base.wrap(Array, memoryref(mem, offset), (m, n))

# Throws unless `bytes`, the memory the workspace `what` holds, is within `limit`.
function _check_memory(what::String, bytes::Integer, limit::Integer)
    bytes <= limit ||
        throw(ArgumentError(@msg("geometry: $(what) needs $(bytes) bytes, above memory_limit_bytes = $(limit)")))
    return nothing
end

# The bytes of every array of a `RedundantInternals{T}` with `nq` primitives over `n` atoms: B, its
# scratch copy and the two pseudo-inverses `Binv` (4 of `nq × 3n`), `Ginv` and its scratch copy
# (2 of `nq × nq`), the eigensolver's three `nq × nq` matrices and four vectors, four vectors of
# length `nq` and one of `3n`, and the `nq` primitives.
_internals_bytes(::Type{T}, nq::Int, n::Int) where {T} =
    sizeof(T) * (12 * n * nq + 5 * nq^2 + 8 * nq + 3 * n) + sizeof(Primitive) * nq

# The coordinates of `mol` as a `3 × natom` matrix, read through the axes of its atoms.
function _coordinates(mol::Molecule{T}) where {T}
    atoms = mol.atoms
    X = Matrix{T}(undef, 3, length(atoms))
    for (c, i) in enumerate(eachindex(atoms))
        p = atoms[i].position
        X[1, c] = p[1]
        X[2, c] = p[2]
        X[3, c] = p[3]
    end
    return X
end

# The atoms of `mol` moved in place to the positions `X` (`3 × natom`, bohr).
function _place_atoms!(mol::Molecule{T}, X::AbstractMatrix{T}) where {T}
    atoms = mol.atoms
    for a in eachindex(atoms)
        p = atoms[a]
        atoms[a] = Atom{T}(p.Z, p.symbol, SVector{3, T}(X[1, a], X[2, a], X[3, a]), p.ghost, p.mass)
    end
    return nothing
end

# --- the coordinates as functions of the atom positions -------------------------------------------
# One formula per kind, written for any real number type: evaluated on floats it gives the value,
# on PureTaylor series seeded in the atom coordinates it gives the B-matrix row.

@inline _sub(a, b) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline _dot(a, b) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline _cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

# atan2(y, x). For series only the derivatives are meaningful: the branch keeps the quotient of
# smaller magnitude, whose arctangent has the derivatives of atan2 wherever the denominator is nonzero.
_atan2(y::AbstractFloat, x::AbstractFloat) = atan(y, x)
_atan2(y::Taylor, x::Taylor) = abs(value(y)) <= abs(value(x)) ? atan(y / x) : -atan(x / y)

@inline _stretch(p1, p2) = (d = _sub(p1, p2); sqrt(_dot(d, d)))

# The angle at the vertex p2: atan2(|u × v|, u · v) for u = p1 − p2, v = p3 − p2.
@inline function _bend(p1, p2, p3)
    u = _sub(p1, p2)
    v = _sub(p3, p2)
    c = _cross(u, v)
    return _atan2(sqrt(_dot(c, c)), _dot(u, v))
end

# The dihedral angle of the chain p1–p2–p3–p4 through the normals of its two planes.
@inline function _torsion(p1, p2, p3, p4)
    b1 = _sub(p2, p1)
    b2 = _sub(p3, p2)
    b3 = _sub(p4, p3)
    n1 = _cross(b1, b2)
    n2 = _cross(b2, b3)
    m1 = _cross(n1, b2)
    return _atan2(_dot(m1, n2) / sqrt(_dot(b2, b2)), _dot(n1, n2))
end

Base.@propagate_inbounds _point(X, a) = (X[1, a], X[2, a], X[3, a])

# The value of `p` at the geometry `X`.
function _value(p::Primitive, X::AbstractMatrix)
    if p.kind === Stretch
        return _stretch(_point(X, p.i), _point(X, p.j))
    elseif p.kind === Bend
        return _bend(_point(X, p.i), _point(X, p.j), _point(X, p.k))
    end
    return _torsion(_point(X, p.i), _point(X, p.j), _point(X, p.k), _point(X, p.l))
end

# The `N` coordinates `x` as first-order series, each in its own variable.
@generated function _seed(::Val{N}, x::NTuple{N}) where {N}
    return Expr(:tuple, (:(variable(Val($N), Val(1), Val($k), x[$k])) for k in 1:N)...)
end

# Row `row` of `B` from the series `f` of the `N = 3 length(atoms)` coordinates of `atoms`: the first
# derivatives, in the columns of those atoms; all other entries of the row are zero.
function _scatter_row!(B::AbstractMatrix{T}, row::Int, f, atoms::NTuple{n, Int}, ::Val{N}) where {T, n, N}
    for c in axes(B, 2)
        B[row, c] = zero(T)
    end
    d = derivatives(f, ntuple(_ -> one(T), Val(N)))
    for m in 1:N
        B[row, 3 * (atoms[(m - 1) ÷ 3 + 1] - 1) + (m - 1) % 3 + 1] = d[m + 1]
    end
    return nothing
end

function _stretch_row!(B, row, p, X)
    v = _seed(Val(6), (X[1, p.i], X[2, p.i], X[3, p.i], X[1, p.j], X[2, p.j], X[3, p.j]))
    f = _stretch((v[1], v[2], v[3]), (v[4], v[5], v[6]))
    return _scatter_row!(B, row, f, (p.i, p.j), Val(6))
end

function _bend_row!(B, row, p, X)
    v = _seed(
        Val(9), (X[1, p.i], X[2, p.i], X[3, p.i], X[1, p.j], X[2, p.j], X[3, p.j], X[1, p.k], X[2, p.k], X[3, p.k])
    )
    f = _bend((v[1], v[2], v[3]), (v[4], v[5], v[6]), (v[7], v[8], v[9]))
    return _scatter_row!(B, row, f, (p.i, p.j, p.k), Val(9))
end

function _torsion_row!(B, row, p, X)
    v = _seed(
        Val(12), (
            X[1, p.i], X[2, p.i], X[3, p.i], X[1, p.j], X[2, p.j], X[3, p.j],
            X[1, p.k], X[2, p.k], X[3, p.k], X[1, p.l], X[2, p.l], X[3, p.l],
        )
    )
    f = _torsion((v[1], v[2], v[3]), (v[4], v[5], v[6]), (v[7], v[8], v[9]), (v[10], v[11], v[12]))
    return _scatter_row!(B, row, f, (p.i, p.j, p.k, p.l), Val(12))
end

# Row `row` of `B` for the primitive `p` at `X`: the derivative of its value with respect to every
# coordinate, by forward-mode automatic differentiation of the formula of its kind.
function _bmatrix_row!(B::AbstractMatrix, row::Int, p::Primitive, X::AbstractMatrix)
    if p.kind === Stretch
        _stretch_row!(B, row, p, X)
    elseif p.kind === Bend
        _bend_row!(B, row, p, X)
    else
        _torsion_row!(B, row, p, X)
    end
    return nothing
end

# --- building the primitives --------------------------------------------------------------------

# The covalent radius (bohr) of the bond criterion: H, C, N, O, F, S and Cl have their own, every
# other element 1.0 Å.
function _bond_radius(Z::Int)
    r = Z == 1 ? 0.31 : Z == 6 ? 0.76 : Z == 7 ? 0.71 : Z == 8 ? 0.66 : Z == 9 ? 0.57 : Z == 16 ? 1.05 : Z == 17 ? 1.02 : 1.0
    return r / BOHR_TO_ANGSTROM
end

# A bond is a distance below this factor times the sum of the covalent radii; a bend is a bond angle
# strictly between these limits (degrees).
const BOND_FACTOR = 1.3
const BEND_MIN = 20.0
const BEND_MAX = 175.0

_in_bend_window(X, i, j, k) = BEND_MIN < rad2deg(_bend(_point(X, i), _point(X, j), _point(X, k))) < BEND_MAX

# The primitives of a geometry are produced in a fixed order by `_traverse`, into a sink that either
# collects them or compares each with the list it holds, so that the same traversal builds a list and
# checks, without allocating, that a geometry still gives it.
struct _CollectSink
    prims::Vector{Primitive}
end

mutable struct _CompareSink
    const prims::Vector{Primitive}
    count::Int
    same::Bool
end

@inline _emit(s::_CollectSink, p::Primitive) = (push!(s.prims, p); nothing)

@inline function _emit(s::_CompareSink, p::Primitive)
    s.count += 1
    (s.count <= length(s.prims) && s.prims[s.count] == p) || (s.same = false)
    return nothing
end

# The stretches (pairs below the bond limit, in the order of `i < j`), the bends at each vertex over
# the pairs of its neighbors, and, with `torsions`, a torsion for every chain i–j–k–l of bonds whose
# two bends are in the window (each once, with j < k). With no stretch at all, every pair is a stretch.
# `nbr` (`n × n`) and `cnt` (`n`) hold the neighbors of each atom in increasing order.
function _traverse(sink, X::Matrix{T}, Z::Vector{Int}, torsions::Bool, nbr::Matrix{Int}, cnt::Vector{Int}) where {T}
    n = size(X, 2)
    fill!(cnt, 0)
    nstretch = 0
    for i in 1:n, j in (i + 1):n
        d = _stretch(_point(X, i), _point(X, j))
        iszero(d) && throw(ArgumentError(@msg("geometry: atoms $(i) and $(j) coincide")))
        if d < T(BOND_FACTOR) * (T(_bond_radius(Z[i])) + T(_bond_radius(Z[j])))
            _emit(sink, Primitive(Stretch, i, j, 0, 0))
            cnt[i] += 1
            nbr[cnt[i], i] = j
            cnt[j] += 1
            nbr[cnt[j], j] = i
            nstretch += 1
        end
    end
    for j in 1:n, a in 1:cnt[j], b in (a + 1):cnt[j]
        i, k = nbr[a, j], nbr[b, j]
        _in_bend_window(X, i, j, k) && _emit(sink, Primitive(Bend, i, j, k, 0))
    end
    if torsions
        for j in 1:n, c in 1:cnt[j]
            k = nbr[c, j]
            k > j || continue
            for a in 1:cnt[j], b in 1:cnt[k]
                i, l = nbr[a, j], nbr[b, k]
                (i == k || l == j || i == l) && continue
                if _in_bend_window(X, i, j, k) && _in_bend_window(X, j, k, l)
                    _emit(sink, Primitive(Torsion, i, j, k, l))
                end
            end
        end
    end
    if iszero(nstretch) && n > 1
        for i in 1:n, j in (i + 1):n
            _emit(sink, Primitive(Stretch, i, j, 0, 0))
        end
    end
    return nothing
end

function _primitives(X::Matrix{T}, Z::Vector{Int}, torsions::Bool) where {T}
    n = size(X, 2)
    sink = _CollectSink(Primitive[])
    _traverse(sink, X, Z, torsions, zeros(Int, n, n), zeros(Int, n))
    return sink.prims
end

# Whether the geometry `X` gives exactly the list the sink holds; `nbr` and `cnt` are scratch.
function _same_primitives!(sink::_CompareSink, X::Matrix{T}, Z::Vector{Int}, torsions::Bool, nbr::Matrix{Int}, cnt::Vector{Int}) where {T}
    sink.count = 0
    sink.same = true
    _traverse(sink, X, Z, torsions, nbr, cnt)
    return sink.same && sink.count == length(sink.prims)
end

# Whether every atom lies on the line through the first atom and the atom farthest from it.
function _collinear(X::Matrix{T}) where {T}
    n = size(X, 2)
    n <= 2 && return true
    far, L = 1, zero(T)
    for a in 2:n
        d = _stretch(_point(X, a), _point(X, 1))
        d > L && ((far, L) = (a, d))
    end
    e = _sub(_point(X, far), _point(X, 1))
    for a in 2:n
        c = _cross(e, _sub(_point(X, a), _point(X, 1)))
        sqrt(_dot(c, c)) / L > sqrt(eps(T)) * L && return false
    end
    return true
end

# --- values, B-matrix, pseudo-inverse -----------------------------------------------------------

function _check_geometry(ri::RedundantInternals, X::AbstractMatrix)
    Base.require_one_based_indexing(X)
    size(X) == (3, ri.natom) ||
        throw(DimensionMismatch(@msg("geometry: X must be 3 × $(ri.natom) for $(ri.natom) atoms, got $(size(X, 1)) × $(size(X, 2))")))
    return nothing
end

"""
    primitive_values!(q, ri::RedundantInternals, X) -> q

Write the values of the primitives of `ri` at the geometry `X` (`3 × natom`, bohr) into `q`.
Throws a `DimensionMismatch` unless `X` is `3 × natom` and `q` has one entry per primitive.
"""
function primitive_values!(q::AbstractVector, ri::RedundantInternals, X::AbstractMatrix)
    _check_geometry(ri, X)
    length(q) == length(ri.primitives) ||
        throw(DimensionMismatch(@msg("geometry: q must have $(length(ri.primitives)) entries, got $(length(q))")))
    qi = firstindex(q) - 1
    for (m, p) in enumerate(ri.primitives)
        q[qi + m] = _value(p, X)
    end
    return q
end

# `B` over `prims` at `X`, one row per primitive.
function _fill_bmatrix!(B::AbstractMatrix, prims::Vector{Primitive}, X::AbstractMatrix)
    for (m, p) in enumerate(prims)
        _bmatrix_row!(B, m, p, X)
    end
    return B
end

"""
    bmatrix!(ri::RedundantInternals, X) -> ri

Write the B-matrix of the primitives of `ri` at the geometry `X` (`3 × natom`, bohr) into `ri.B`:
row `m` holds the derivatives of primitive `m` with respect to the coordinates, in the order of
the column-major `vec` of `X`. Each row is the first-order series of its formula, by PureTaylor.
"""
function bmatrix!(ri::RedundantInternals, X::AbstractMatrix)
    _check_geometry(ri, X)
    _fill_bmatrix!(ri.B, ri.primitives, X)
    return ri
end

"""
    bmatrix(ri::RedundantInternals, mol::Molecule) -> Matrix

The B-matrix of the primitives of `ri` at the geometry of `mol`, in a new matrix.
"""
function bmatrix(ri::RedundantInternals{T}, mol::Molecule) where {T}
    X = convert(Matrix{T}, _coordinates(mol))
    _check_geometry(ri, X)
    return _fill_bmatrix!(zeros(T, length(ri.primitives), 3ri.natom), ri.primitives, X)
end

# The eigenvalues of `G` below this are zero: the absolute cutoff 1e-7, and for a precision where the
# rounding of `G` exceeds it, a relative floor of `nq eps` times the largest eigenvalue.
_cutoff(λmax::T, nq::Int) where {T} = max(T(1.0e-7), nq * eps(T) * λmax)

# `Ginv = G⁻¹` for the symmetric positive semidefinite `G` by its Cholesky factorization, when
# that is the pseudo-inverse: returns whether it is. `1 / ‖G⁻¹‖_F` is at most the smallest eigenvalue,
# and `tr G` at least the largest, so a bound above `_cutoff(tr G, nq)` shows that no eigenvalue is
# dropped. `G` is not modified; on `false` `Ginv` holds scratch.
function _cholesky_inverse!(Ginv::Matrix{T}, G::Matrix{T}) where {T}
    nq = size(G, 1)
    copyto!(Ginv, G)
    iszero(potrf!('U', Ginv)[2]) || return false
    potri!('U', Ginv)
    s = zero(T)
    trace = zero(T)
    for j in 1:nq
        trace += G[j, j]
        s += Ginv[j, j]^2
        for i in 1:(j - 1)
            s += 2 * Ginv[i, j]^2
            Ginv[j, i] = Ginv[i, j]
        end
    end
    return sqrt(s) * _cutoff(trace, nq) < 1
end

# `Ginv = G⁺` and `Binv = Bᵀ G⁺` from `B`, with `G = B Bᵀ` and its symmetric eigendecomposition in
# `eig`; returns the number of eigenvalues above the cutoff. With `try_inverse`, a `G` that
# `_cholesky_inverse!` accepts skips the eigendecomposition.
function _pseudo_inverse!(Binv::Matrix{T}, Ginv::Matrix{T}, B::Matrix{T}, eig::EigenWorkspace{T}, try_inverse::Bool = false) where {T}
    nq = size(B, 1)
    iszero(nq) && return 0
    mul!(eig.B, B, B')
    if try_inverse && _cholesky_inverse!(Ginv, eig.B)
        mul!(Binv, B', Ginv)
        return nq
    end
    symmetric_eigen!(eig.λ, eig.V, eig.B, eig)
    cut = _cutoff(eig.λ[nq], nq)
    rank = 0
    W = eig.A
    for j in 1:nq
        s = eig.λ[j] > cut ? inv(eig.λ[j]) : zero(T)
        rank += eig.λ[j] > cut
        for i in 1:nq
            W[i, j] = eig.V[i, j] * s
        end
    end
    mul!(Ginv, W, eig.V')
    mul!(Binv, B', Ginv)
    return rank
end

"""
    ginverse!(ri::RedundantInternals) -> ri

Compute from `ri.B` the pseudo-inverse `ri.Ginv` of `G = B Bᵀ` by its symmetric eigendecomposition,
dropping eigenvalues below 1e-7 (and below `nq eps` times the largest, which exceeds 1e-7 only in
single precision), `ri.Binv = Bᵀ Ginv` and `ri.rank`, the number of eigenvalues kept. When the primitives
are no more than the internal degrees of freedom (`3N − 6`, `3N − 5` if `ri.linear`), `G` can have full
rank and its Cholesky inverse is tried first; it is the result when its Frobenius norm shows that
no eigenvalue is below the cutoff.
"""
function ginverse!(ri::RedundantInternals)
    try_inverse = length(ri.primitives) <= 3ri.natom - (ri.linear ? 5 : 6)
    ri.rank = _pseudo_inverse!(ri.Binv, ri.Ginv, ri.B, ri.eig, try_inverse)
    return ri
end

"""
    internals(mol::Molecule; torsions = true, memory_limit_bytes = 2^31) -> RedundantInternals

The redundant internal coordinates of `mol`, with their values, B-matrix and pseudo-inverses at its
geometry. The stretches are the pairs closer than 1.30 times the sum of their covalent radii (H, C,
N, O, F, S and Cl have their own; every other element 1.0 Å), the bends the angles between two bonds
at an atom with 20° < θ < 175°, and, with `torsions`, a torsion for every chain of three bonds whose
two bends are in the window; a molecule with no bond has every pair as a stretch. With
`torsions = false` the primitives are the oracle's, which do not span the internal space of a ring.

Throws an `ArgumentError` for two coinciding atoms, when the arrays of the result (`12 N nq + 5 nq² +
8 nq + 3 N` entries and `nq` primitives, for `N` atoms) would exceed `memory_limit_bytes`, and, unless `torsions = false`, when the primitives do not span the `3N − 6` internal degrees of freedom
(`3N − 5` of a linear molecule): this is the case for a molecule that is linear or has a bend above
175°, and for one whose bonds leave it in separate fragments. The message names the rank and
`CartesianBFGS()`, which needs no internal coordinates.
"""
function internals(mol::Molecule{T}; torsions::Bool = true, memory_limit_bytes::Int = 2^31) where {T}
    X = _coordinates(mol)
    n = size(X, 2)
    Z = Int[basis_element(mol.atoms[firstindex(mol.atoms) + c - 1]) for c in 1:n]
    prims = _primitives(X, Z, torsions)
    _check_memory("internals", _internals_bytes(T, length(prims), n), memory_limit_bytes)
    ri = RedundantInternals{T}(prims, n)
    primitive_values!(ri.q, ri, X)
    bmatrix!(ri, X)
    ri.linear = n > 1 && _collinear(X)
    ginverse!(ri)
    # The torsion-free set is the oracle's primitive list, which does not span a ring: not checked.
    required = !torsions || n <= 1 ? 0 : ri.linear ? 3n - 5 : 3n - 6
    ri.rank >= required ||
        throw(ArgumentError(@msg("geometry: the $(length(ri.primitives)) primitives span $(ri.rank) of the $(required) internal degrees of freedom; use CartesianBFGS() for this molecule")))
    return ri
end

# The difference `a − b` of two coordinate values of the primitive `p`: a torsion difference is
# wrapped into (−π, π].
function _difference(p::Primitive, a::T, b::T) where {T}
    d = a - b
    p.kind === Torsion || return d
    d = rem(d, 2 * T(π), RoundNearest)
    return d <= -T(π) ? d + 2 * T(π) : d
end

"""
    back_transform!(X, ri::RedundantInternals, dq; maxiter = 10, tol = 1e-6) -> Bool

Move the geometry `X` (`3 × natom`, bohr, the geometry at which `ri` was built) so that its
primitives reach `ri.q + dq`: the Newton iteration `x ← x + B⁺ (q_target − q(x))`, with `B⁺`
rebuilt at each iterate and torsion differences wrapped into (−π, π]. Returns whether the
Euclidean norm of the remaining difference fell below `tol` within `maxiter` iterations; `X` holds the last
iterate either way. `ri` itself is not changed.
"""
function back_transform!(X::AbstractMatrix{T}, ri::RedundantInternals{T}, dq::AbstractVector; maxiter::Int = 10, tol::Real = 1.0e-6) where {T}
    _check_geometry(ri, X)
    nq = length(ri.primitives)
    length(dq) == nq || throw(DimensionMismatch(@msg("geometry: dq must have $(nq) entries, got $(length(dq))")))
    di = firstindex(dq) - 1
    for m in 1:nq
        ri.target[m] = ri.q[m] + dq[di + m]
    end
    for iter in 0:maxiter
        primitive_values!(ri.qw, ri, X)
        s = zero(T)
        for (m, p) in enumerate(ri.primitives)
            ri.r[m] = _difference(p, ri.target[m], ri.qw[m])
            s += ri.r[m]^2
        end
        sqrt(s) < tol && return true
        iter == maxiter && break
        _fill_bmatrix!(ri.Bw, ri.primitives, X)
        _pseudo_inverse!(ri.Binvw, ri.Ginvw, ri.Bw, ri.eig)
        mul!(ri.dx, ri.Binvw, ri.r)
        for a in 1:ri.natom, k in 1:3
            X[k, a] += ri.dx[3 * (a - 1) + k]
        end
    end
    return false
end
