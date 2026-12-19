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
    2.03, 1.76, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.35, 1.20, 1.20, 1.20, 1.20, 1.20, 1.16,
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
    _check_memory("model_hessian", _model_hessian_bytes(T, n), memory_limit_bytes)
    return model_hessian!(zeros(T, 3n, 3n), ModelHessianWorkspace{T}(n), mol, v)
end
