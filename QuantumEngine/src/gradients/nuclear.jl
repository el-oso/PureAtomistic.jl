"""
    nuclear_repulsion_gradient!(G::AbstractMatrix{T}, mol::Molecule) -> G

Add to `G` the gradient of [`nuclear_repulsion`](@ref QuantumEngine.System.nuclear_repulsion) with
respect to the nuclear positions, and return `G`: the terms `Z_A Z_B / |R_A − R_B|` of the atoms
of `mol` with `Z > 0` (ghosts carry no nucleus) and `Z_A q_c / |R_A − r_c|` of those nuclei with
the point charges of `mol`; the point-charge pair terms do not depend on the nuclei. `G` is
`natom × 3`: row `i` (counted from `firstindex(G, 1)`) is atom `i` of `mol.atoms` (counted from its
first index), column `k` axis `k`.

The derivative of each pair term `q / |d|` with respect to the difference vector `d = R_A − R_B`,
`−q d / |d|³`, is added to atom A and subtracted from atom B, so the atom terms sum to zero up to rounding. The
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
        # Atom i's sum is held here and written once; each partner j is written as it comes.
        g1, g2, g3 = zero(T), zero(T), zero(T)
        for j in (i + 1):lastindex(atoms)
            Z_j = atoms[j].Z
            Z_j > 0 || continue
            d = R_i - atoms[j].position
            iszero(d) && throw(ArgumentError(@msg("gradients: atoms $(i) and $(j) coincide")))
            g = _pair_gradient(T(Z_i * Z_j), d)
            g1 += g[1]
            g2 += g[2]
            g3 += g[3]
            # In bounds: `size(G) == (n, 3)` is checked above and `j` is an index of `atoms`, so
            # `og + j - oa` is in `axes(G, 1)` and `c1 + k - 1` in `axes(G, 2)`.
            for k in 1:3
                @inbounds G[og + j - oa, c1 + k - 1] -= g[k]
            end
        end
        for (c, q) in pairs(mol.point_charges)
            d = R_i - q.position
            iszero(d) && throw(ArgumentError(@msg("gradients: atom $(i) sits on point charge $(c)")))
            g = _pair_gradient(T(Z_i) * T(q.charge), d)
            g1 += g[1]
            g2 += g[2]
            g3 += g[3]
        end
        @inbounds G[og + i - oa, c1] += g1
        @inbounds G[og + i - oa, c1 + 1] += g2
        @inbounds G[og + i - oa, c1 + 2] += g3
    end
    return G
end

# The gradient of `q / |d|` with respect to `d`, `−q d / |d|³`. The closed form runs at the cost of the
# energy term; first-order forward mode over the three components of `d` takes 1.6 times as long per pair.
@inline function _pair_gradient(q::T, d) where {T}
    x, y, z = T(d[1]), T(d[2]), T(d[3])
    r⁻¹ = inv(sqrt(x * x + y * y + z * z))
    s = -q * r⁻¹ * r⁻¹ * r⁻¹
    return (s * x, s * y, s * z)
end
