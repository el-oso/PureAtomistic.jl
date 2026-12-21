"""
    ModelHessianWorkspace{T}(natom)

The buffers of [`model_hessian!`](@ref) for `natom` atoms: the positions `X` (`3 × natom`, bohr) and
the covalent radii `r` (bohr) of the atoms.
"""
struct ModelHessianWorkspace{T <: AbstractFloat}
    natom::Int
    X::Matrix{T}
    r::Vector{T}
    function ModelHessianWorkspace{T}(natom) where {T}
        natom >= 0 ||
            throw(ArgumentError(@msg("geometry: the workspace needs a number of atoms of at least 0, got $(natom)")))
        return new{T}(natom, zeros(T, 3, natom), zeros(T, natom))
    end
end

# The bytes of the allocating `model_hessian`: `H` (`3n × 3n`) and the workspace (`4n` entries).
_model_hessian_bytes(::Type{T}, n::Int) where {T} = sizeof(T) * (9 * n^2 + 4 * n)

# Covalent radii (Å) for Z = 1 to 48; every heavier element has 1.5 Å.
const _COVALENT_RADII = (
    0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58, 1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06,
    2.03, 1.76, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.2, 1.2, 1.2, 1.2, 1.2, 1.16,
    1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45, 1.45,
)

_covalent_radius(Z::Int) = (1 <= Z <= length(_COVALENT_RADII) ? _COVALENT_RADII[Z] : 1.5) / BOHR_TO_ANGSTROM

# The positions and radii of `mol` into `ws`, read through the axes of its atoms.
function _load!(ws::ModelHessianWorkspace{T}, mol::Molecule) where {T}
    atoms = mol.atoms
    length(atoms) == ws.natom ||
        throw(DimensionMismatch(@msg("geometry: the workspace is for $(ws.natom) atoms, the molecule has $(length(atoms))")))
    for (c, i) in enumerate(eachindex(atoms))
        p = atoms[i].position
        ws.X[1, c] = p[1]
        ws.X[2, c] = p[2]
        ws.X[3, c] = p[3]
        ws.r[c] = _covalent_radius(basis_element(atoms[i]))
    end
    return ws
end

# The force constant of the pair spring (Ha/bohr²) at the distance `dist`, `radii` the sum of the
# covalent radii of the pair, and the decay per bohr, as in the oracle's simplified Lindh model.
const _SPRING = 0.45
const _DECAY = 0.529177
const _DIAGONAL_SHIFT = 0.05

# Adds the spring of the pair (i, j): `-k d dᵀ / |d|²` into the off-diagonal blocks, and its negative
# into the diagonal blocks of both atoms, `d = x_i − x_j`.
function _lindh_pair!(H::AbstractMatrix{T}, X::Matrix{T}, r::Vector{T}, i::Int, j::Int) where {T}
    dx, dy, dz = X[1, i] - X[1, j], X[2, i] - X[2, j], X[3, i] - X[3, j]
    d2 = dx * dx + dy * dy + dz * dz
    iszero(d2) && throw(ArgumentError(@msg("geometry: atoms $(i) and $(j) coincide")))
    dist = max(sqrt(d2), T(1.0e-4))
    k = T(_SPRING) * exp(-T(_DECAY) * (dist - r[i] - r[j]))
    d = (dx, dy, dz)
    for a in 1:3, b in 1:3
        v = (d[a] * d[b]) * (k / d2)   # d[a] * d[b] first: v is exactly symmetric in (a, b)
        H[3 * (i - 1) + a, 3 * (j - 1) + b] = -v
        H[3 * (j - 1) + b, 3 * (i - 1) + a] = -v
        H[3 * (i - 1) + a, 3 * (i - 1) + b] += v
        H[3 * (j - 1) + a, 3 * (j - 1) + b] += v
    end
    return nothing
end

"""
    model_hessian!(H, ws::ModelHessianWorkspace, mol::Molecule, ::Val{:lindh_simplified}) -> H

Write into `H` (`3N × 3N`, Ha/bohr², the order of the column-major `vec` of the `3 × N` coordinates)
the oracle's simplified Lindh model Hessian: for every pair of atoms a spring of force constant
`0.45 exp(−0.529177 (r − R_i − R_j))` along the bond (`R` the covalent radii), the diagonal blocks
fixed by translational invariance, and `0.05` added to the diagonal so that the six zero modes are
positive. It is symmetric positive definite. A molecule of one atom has `H = 0.5 I`. Throws an
`ArgumentError` for two coinciding atoms and a `DimensionMismatch` for a `H` or `ws` of another size.
"""
function model_hessian!(H::AbstractMatrix{T}, ws::ModelHessianWorkspace{T}, mol::Molecule, ::Val{:lindh_simplified}) where {T}
    Base.require_one_based_indexing(H)
    n = ws.natom
    size(H) == (3n, 3n) ||
        throw(DimensionMismatch(@msg("geometry: H must be $(3n) × $(3n) for $(n) atoms, got $(size(H, 1)) × $(size(H, 2))")))
    _load!(ws, mol)
    fill!(H, zero(T))
    if n <= 1
        for c in 1:(3n)
            H[c, c] = T(0.5)
        end
        return H
    end
    for i in 1:n, j in (i + 1):n
        _lindh_pair!(H, ws.X, ws.r, i, j)
    end
    for c in 1:(3n)
        H[c, c] += T(_DIAGONAL_SHIFT)
    end
    return H
end

"""
    model_hessian(mol::Molecule, ::Val{:lindh_simplified}; memory_limit_bytes = 2^31) -> Matrix

The model Hessian of [`model_hessian!`](@ref) in a new `3N × 3N` matrix. Throws an `ArgumentError` when
the matrix and the workspace would exceed `memory_limit_bytes`.
"""
function model_hessian(mol::Molecule{T}, v::Val; memory_limit_bytes::Int = 2^31) where {T}
    n = length(mol.atoms)
    _check_memory("model_hessian", _model_hessian_bytes(T, n, v), memory_limit_bytes)
    return model_hessian!(zeros(T, 3n, 3n), _hessian_workspace(T, n, v), mol, v)
end

# --- the Lindh model ------------------------------------------------------------------------------

# Force constants (Ha/rad² and Ha/bohr²) of the stretch, bend and torsion terms, and the tables of
# the decay `α` and the reference distance `r_ref` (bohr) of `ρ_ij = exp(α_ij (r_ref,ij² − r_ij²))` by
# the rows of the periodic table of the two atoms (H and He, Li to Ne, heavier), from Table 1 of
# R. Lindh, A. Bernhardsson, G. Karlström and P.-Å. Malmqvist, Chem. Phys. Lett. 241, 423 (1995),
# doi:10.1016/0009-2614(95)00646-L. The same values are tabulated by two independent implementations, checked as cross-references, for
# every entry: the `LindhParameters` of MLIP Studio (`optimizers/lindh.py`) and the `_ALPHA`, `_RREF`
# and `K_*` of molssi-seamm's `seamm_optimizer` (`model_hessian.py`); pysisyphus
# (`optimizers/guess_hessians.py`) lists the same force constants and decays and the value 2.87 bohr for
# two second-row atoms.
const _LINDH_STRETCH = 0.45
const _LINDH_BEND = 0.15
const _LINDH_TORSION = 0.005
const _LINDH_ALPHA = [1.0 0.3949 0.3949; 0.3949 0.28 0.28; 0.3949 0.28 0.28]
const _LINDH_RREF = [1.35 2.1 2.53; 2.1 2.87 3.4; 2.53 3.4 3.4]

_lindh_row(Z::Int) = Z <= 2 ? 1 : (Z <= 10 ? 2 : 3)

"""
    LindhWorkspace{T}(natom)

The buffers of [`model_hessian!`](@ref) with `Val(:lindh)` for `natom` atoms: the positions `X`
(`3 × natom`, bohr), the rows of the atoms in the periodic table, the matrix `ρ` of the pairs and the
scratch of one term (the atoms of the term, their positions and the derivative row `b`).
"""
struct LindhWorkspace{T <: AbstractFloat}
    natom::Int
    X::Matrix{T}
    rows::Vector{Int}
    rho::Matrix{T}
    idx::Vector{Int}
    Xl::Matrix{T}
    b::Matrix{T}
    function LindhWorkspace{T}(natom) where {T}
        natom >= 0 ||
            throw(ArgumentError(@msg("geometry: the workspace needs a number of atoms of at least 0, got $(natom)")))
        return new{T}(natom, zeros(T, 3, natom), zeros(Int, natom), zeros(T, natom, natom), zeros(Int, 4), zeros(T, 3, 4), zeros(T, 1, 12))
    end
end

# The bytes of the allocating `model_hessian` with `Val(:lindh)`: `H` (`3n × 3n`) and the workspace
# (`n² + 3n` entries of `T`, `n + 4` integers and the scratch of 24 entries of `T`).
_model_hessian_bytes(::Type{T}, n::Int, ::Val{:lindh}) where {T} = sizeof(T) * (9 * n^2 + n^2 + 3 * n + 24) + sizeof(Int) * (n + 4)
_model_hessian_bytes(::Type{T}, n::Int, ::Val) where {T} = _model_hessian_bytes(T, n)

_hessian_workspace(::Type{T}, n::Int, ::Val{:lindh}) where {T} = LindhWorkspace{T}(n)
_hessian_workspace(::Type{T}, n::Int, ::Val) where {T} = ModelHessianWorkspace{T}(n)

# ρ of every pair into `ws.rho` (zero on the diagonal) and the largest value.
function _lindh_rho!(ws::LindhWorkspace{T}) where {T}
    n = ws.natom
    fill!(ws.rho, zero(T))
    top = zero(T)
    for i in 1:n, j in (i + 1):n
        dx, dy, dz = ws.X[1, i] - ws.X[1, j], ws.X[2, i] - ws.X[2, j], ws.X[3, i] - ws.X[3, j]
        d2 = dx * dx + dy * dy + dz * dz
        iszero(d2) && throw(ArgumentError(@msg("geometry: atoms $(i) and $(j) coincide")))
        a, b = ws.rows[i], ws.rows[j]
        v = exp(T(_LINDH_ALPHA[a, b]) * (T(_LINDH_RREF[a, b])^2 - d2))
        ws.rho[i, j] = v
        ws.rho[j, i] = v
        top = max(top, v)
    end
    return top
end

# Adds `w b bᵀ` to `H`, `b` the derivatives of the primitive of `kind` on the first `n` atoms listed in
# `ws.idx`, in the columns of those atoms.
function _lindh_term!(H::AbstractMatrix{T}, ws::LindhWorkspace{T}, kind::PrimitiveKind, n::Int, w::T) where {T}
    for p in 1:n, c in 1:3
        ws.Xl[c, p] = ws.X[c, ws.idx[p]]
    end
    _bmatrix_row!(ws.b, 1, Primitive(kind, 1, 2, n >= 3 ? 3 : 0, n >= 4 ? 4 : 0), ws.Xl)
    for p in 1:n, q in 1:n
        ap, aq = ws.idx[p], ws.idx[q]
        for s in 1:3, t in 1:3
            H[3 * (ap - 1) + s, 3 * (aq - 1) + t] += (ws.b[1, 3 * (p - 1) + s] * ws.b[1, 3 * (q - 1) + t]) * w
        end
    end
    return nothing
end

"""
    model_hessian!(H, ws::LindhWorkspace, mol::Molecule, ::Val{:lindh}; screen = true) -> H

Write into `H` (`3N × 3N`, Ha/bohr², the order of the column-major `vec` of the `3 × N` coordinates)
the model Hessian of Lindh, Bernhardsson, Karlström and Malmqvist, Chem. Phys. Lett. 241, 423 (1995):
`H = Σ k_p ρ_p b_p b_pᵀ`, the sum over every stretch `i–j` (`k = 0.45`, `ρ_ij`), bend `i–j–k` (`k = 0.15`,
`ρ_ij ρ_jk`) and torsion `i–j–k–l` (`k = 0.005`, `ρ_ij ρ_jk ρ_kl`) of the atoms of the molecule, `b_p` the
derivatives of the primitive's value with respect to the coordinates and `ρ_ij = exp(α_ij (r_ref,ij² − r_ij²))`
with `α` and `r_ref` by the periodic-table rows of the two atoms. The force constants and the tables of `α` and `r_ref` are those of Table 1 of the paper, which two independent open implementations (MLIP Studio, `optimizers/lindh.py`, and molssi-seamm's `seamm_optimizer`, `model_hessian.py`) tabulate identically; pysisyphus (`optimizers/guess_hessians.py`) agrees on the force constants, the decays and `r_ref(2, 2)`. The sum is invariant under translation and
rotation, so `H` is positive semidefinite with the six zero modes of a non-linear molecule.

A bend or torsion through an angle outside the window of the redundant internal coordinates (20° to 175°)
is left out, as its coordinate is singular or its weight negligible. With `screen = true` a term is also
left out when its `ρ` product is below `eps(T)` times the largest value that product can take (the
`ρ` of the closest pair raised to the number of its pairs); `screen = false` sums every term. A molecule of
one atom has `H = 0`. Throws an `ArgumentError` for two coinciding atoms and a `DimensionMismatch` for a
`H` or `ws` of another size.
"""
function model_hessian!(H::AbstractMatrix{T}, ws::LindhWorkspace{T}, mol::Molecule, ::Val{:lindh}; screen::Bool = true) where {T}
    Base.require_one_based_indexing(H)
    n = ws.natom
    size(H) == (3n, 3n) ||
        throw(DimensionMismatch(@msg("geometry: H must be $(3n) × $(3n) for $(n) atoms, got $(size(H, 1)) × $(size(H, 2))")))
    atoms = mol.atoms
    length(atoms) == n ||
        throw(DimensionMismatch(@msg("geometry: the workspace is for $(n) atoms, the molecule has $(length(atoms))")))
    for (c, i) in enumerate(eachindex(atoms))
        p = atoms[i].position
        ws.X[1, c] = p[1]
        ws.X[2, c] = p[2]
        ws.X[3, c] = p[3]
        ws.rows[c] = _lindh_row(basis_element(atoms[i]))
    end
    fill!(H, zero(T))
    n <= 1 && return H
    top = _lindh_rho!(ws)
    ρ = ws.rho
    tol1 = screen ? eps(T) * top : zero(T)
    tol2 = screen ? eps(T) * top^2 : zero(T)
    tol3 = screen ? eps(T) * top^3 : zero(T)
    for i in 1:n, j in (i + 1):n
        ρ[i, j] < tol1 && continue
        ws.idx[1] = i
        ws.idx[2] = j
        _lindh_term!(H, ws, Stretch, 2, T(_LINDH_STRETCH) * ρ[i, j])
    end
    for j in 1:n, i in 1:n
        i == j && continue
        for k in (i + 1):n
            k == j && continue
            p2 = ρ[i, j] * ρ[j, k]
            p2 < tol2 && continue
            _in_bend_window(ws.X, i, j, k) || continue
            ws.idx[1] = i
            ws.idx[2] = j
            ws.idx[3] = k
            _lindh_term!(H, ws, Bend, 3, T(_LINDH_BEND) * p2)
        end
    end
    for j in 1:n, k in (j + 1):n
        for i in 1:n
            (i == j || i == k) && continue
            p2 = ρ[i, j] * ρ[j, k]
            p2 < tol2 && continue
            _in_bend_window(ws.X, i, j, k) || continue
            for l in 1:n
                (l == i || l == j || l == k) && continue
                p3 = p2 * ρ[k, l]
                p3 < tol3 && continue
                _in_bend_window(ws.X, j, k, l) || continue
                ws.idx[1] = i
                ws.idx[2] = j
                ws.idx[3] = k
                ws.idx[4] = l
                _lindh_term!(H, ws, Torsion, 4, T(_LINDH_TORSION) * p3)
            end
        end
    end
    return H
end
