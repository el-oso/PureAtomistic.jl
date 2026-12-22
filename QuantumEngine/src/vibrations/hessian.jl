# The Hessian of generic evaluators by forward-mode automatic differentiation.

"""
    AD_CHUNK

The number of coordinates differentiated in one evaluator call of [`hessian`](@ref): each call
carries first-order series in `AD_CHUNK` variables, so a molecule of `N` atoms takes
`cld(3N, AD_CHUNK)` calls.
"""
const AD_CHUNK = 9

"""
    hessian(evaluator, mol::Molecule{T}) -> HessianResult{T}

The nuclear Hessian of `evaluator(mol) -> (E, G)` or `(E, G, μ)` (`G` the `3 × N` gradient in
Ha/bohr, `μ` the dipole in e bohr) by forward-mode automatic differentiation of the gradient: the
positions become first-order PureTaylor series, [`AD_CHUNK`](@ref) coordinates per call (the last
call padded), and column `j` of the Hessian is the derivative of `vec(G)` with respect to
coordinate `j = 3(a − 1) + k`. When the evaluator returns a dipole, `apt[:, j]` is its derivative;
otherwise `apt` is `0 × 0`. The evaluator must accept a `Molecule` whose positions are PureTaylor
numbers; one that does not raises its own `MethodError`. Point charges of `mol` are held fixed:
they enter as constant series and the Hessian has no columns for them.

The Hessian is symmetrized; an asymmetry above `16 eps ‖H‖` (Frobenius) before that is an
evaluator error and throws an `ErrorException`. A ghost atom throws an `ArgumentError` before any
evaluation.
"""
hessian(evaluator, mol::Molecule) = _hessian(evaluator, mol, Val(AD_CHUNK))

# Ghost atoms have basis functions but no mass and no nuclear motion.
function _check_no_ghosts(mol::Molecule)
    for (c, a) in enumerate(mol.atoms)
        a.ghost && throw(ArgumentError(@msg("vibrations: atom $(c) is a ghost; the Hessian has no ghost atoms")))
    end
    return nothing
end

function _hessian(evaluator, mol::Molecule{T}, ::Val{C}) where {T, C}
    _check_no_ghosts(mol)
    atoms = mol.atoms
    natom = length(atoms)
    n = 3natom
    S = Taylor{C, 1, (1 << C) - 1, T, C + 1}
    H = zeros(T, n, n)
    apt = zeros(T, 0, 0)
    energy = zero(T)
    gradient = zeros(T, 3, natom)
    for j0 in 1:C:n
        r = evaluator(_seeded(S, mol, j0))
        if j0 == 1
            energy = value(r[1])
            _values!(gradient, r[2])
        end
        _columns!(H, r[2], j0)
        μ = _dipole(r)
        if !isnothing(μ)
            isempty(apt) && (apt = zeros(T, 3, n))
            _columns!(apt, μ, j0)
        end
    end
    asym = zero(T)
    for j in 1:n, i in 1:(j - 1)
        asym = max(asym, abs(H[i, j] - H[j, i]))
    end
    nrm = sqrt(sum(abs2, H))
    asym <= 16 * eps(T) * nrm ||
        error(@msg("vibrations: the Hessian of the evaluator is not symmetric: |H − Hᵀ| = $(Float64(asym)), 16 eps ‖H‖ = $(Float64(16 * eps(T) * nrm))"))
    for j in 1:n, i in 1:(j - 1)
        H[i, j] = H[j, i] = (H[i, j] + H[j, i]) / 2
    end
    return HessianResult{T}(Symmetric(H), energy, gradient, apt, zero(T), 0, :generic_ad)
end

# `mol` with its positions as series of type `S`: coordinate `j0 + s − 1` carries variable `s`.
function _seeded(::Type{S}, mol::Molecule{T}, j0::Int) where {C, T, S <: Taylor{C}}
    atoms = mol.atoms
    seeded = Vector{Atom{S}}(undef, length(atoms))
    for (a, i) in enumerate(eachindex(atoms))
        at = atoms[i]
        x = ntuple(k -> _coordinate(S, at.position[k], 3(a - 1) + k - j0 + 1), Val(3))
        seeded[a] = Atom{S}(at.Z, at.symbol, SVector{3, S}(x), at.ghost, S(_series(S, at.mass, 0)))
    end
    pcs = [PointCharge{S}(S(_series(S, p.charge, 0)), SVector{3, S}(ntuple(k -> S(_series(S, p.position[k], 0)), Val(3)))) for p in mol.point_charges]
    return Molecule(seeded; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = pcs)
end

_coordinate(::Type{S}, x, s::Int) where {S} = S(_series(S, x, s))

# The coefficients of `x + u_s` (`x` alone when `s` is not in `1:C`).
_series(::Type{<:Taylor{C, 1, M, T}}, x, s::Int) where {C, M, T} =
    ntuple(l -> l == 1 ? T(x) : (l - 1 == s ? one(T) : zero(T)), Val(C + 1))

_dipole(::Tuple{Any, Any}) = nothing
_dipole(r::Tuple{Any, Any, Any}) = r[3]

# The values of the series `G` into `out`.
function _values!(out::AbstractMatrix, G::AbstractMatrix)
    for (o, g) in zip(eachindex(out), eachindex(G))
        out[o] = value(G[g])
    end
    return out
end

# Columns `j0:j0 + C − 1` (those within `out`) of `out` from the first-order parts of `vec(F)`.
function _columns!(out::AbstractMatrix{T}, F::AbstractArray, j0::Int) where {T}
    length(F) == size(out, 1) ||
        throw(DimensionMismatch(@msg("vibrations: the evaluator returned $(length(F)) entries where $(size(out, 1)) are needed")))
    for (row, f) in enumerate(eachindex(F))
        d = _first_order(F[f])
        for s in eachindex(d)
            j = j0 + s - 1
            j <= size(out, 2) && (out[row, j] = d[s])
        end
    end
    return out
end

# The first derivatives of a series in its `C` variables.
_first_order(x::Taylor{C, 1, M, T}) where {C, M, T} = ntuple(s -> coefficient(x, ntuple(v -> v == s ? 1 : 0, Val(C))), Val(C))
