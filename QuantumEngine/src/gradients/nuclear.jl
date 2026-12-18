"""
    nuclear_repulsion_gradient!(G::AbstractMatrix{T}, mol::Molecule) -> G

Add to `G` the gradient of [`nuclear_repulsion`](@ref QuantumEngine.System.nuclear_repulsion) with
respect to the nuclear positions, and return `G`: the terms `Z_A Z_B / |R_A − R_B|` of the atoms
of `mol` with `Z > 0` (ghosts carry no nucleus) and `Z_A q_c / |R_A − r_c|` of those nuclei with
the point charges of `mol`; the point-charge pair terms do not depend on the nuclei. `G` is
`natom × 3`: row `i` (counted from `firstindex(G, 1)`) is atom `i` of `mol.atoms` (counted from its
first index), column `k` axis `k`.

The derivative of each pair term with respect to the difference vector `d = R_A − R_B` is taken by
forward-mode automatic differentiation (PureTaylor, first order in the three components of `d`); it
is added to atom A and subtracted from atom B, so the atom terms sum to zero up to rounding. The
point charges stay fixed: a pair with a point charge adds to its atom only.

Throws a `DimensionMismatch` unless `G` is `natom × 3`, and an `ArgumentError` when two nuclei
coincide or a nucleus sits on a point charge. Two coinciding point charges do not throw here, since
their pair term does not depend on the nuclei; `nuclear_repulsion` throws for them.
"""
function nuclear_repulsion_gradient!(G::AbstractMatrix{T}, mol::Molecule) where {T <: AbstractFloat}
    atoms = mol.atoms
    n = length(atoms)
    size(G) == (n, 3) ||
        throw(DimensionMismatch(@msg("gradients: G must be $(n) × 3 for $(n) atoms, got $(size(G, 1)) × $(size(G, 2))")))
    oa = firstindex(atoms) - 1
    og = firstindex(G, 1) - 1
    c1 = firstindex(G, 2)
    for i in eachindex(atoms)
        Z_i = atoms[i].Z
        Z_i > 0 || continue
        R_i = atoms[i].position
        for j in eachindex(atoms)
            j > i || continue
            Z_j = atoms[j].Z
            Z_j > 0 || continue
            d = R_i - atoms[j].position
            iszero(d) && throw(ArgumentError(@msg("gradients: atoms $(i) and $(j) coincide")))
            g = _pair_gradient(T(Z_i * Z_j), d)
            for k in 1:3
                G[og + i - oa, c1 + k - 1] += g[k]
                G[og + j - oa, c1 + k - 1] -= g[k]
            end
        end
        for (c, q) in pairs(mol.point_charges)
            d = R_i - q.position
            iszero(d) && throw(ArgumentError(@msg("gradients: atom $(i) sits on point charge $(c)")))
            g = _pair_gradient(T(Z_i) * T(q.charge), d)
            for k in 1:3
                G[og + i - oa, c1 + k - 1] += g[k]
            end
        end
    end
    return G
end

# The gradient of `q / |d|` with respect to `d`, by first-order forward mode in the components of `d`.
@inline function _pair_gradient(q::T, d) where {T}
    x = variable(Val(3), Val(1), Val(1), T(d[1]))
    y = variable(Val(3), Val(1), Val(2), T(d[2]))
    z = variable(Val(3), Val(1), Val(3), T(d[3]))
    f = q * inv(sqrt(x * x + y * y + z * z))
    return (coefficient(f, (1, 0, 0)), coefficient(f, (0, 1, 0)), coefficient(f, (0, 0, 1)))
end
