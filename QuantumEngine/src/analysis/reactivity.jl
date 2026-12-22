# Aromaticity: the harmonic oscillator model of aromaticity (HOMA) of the rings of a molecule.

"""
    RingHOMA{T}

The aromaticity of one ring: its atoms `ring` (indices into the molecule, smallest first, in bonding
order), the index `homa = 1 - en - geo`, its energetic part `en` and geometric part `geo`, and whether
every bond of the ring has parameters (`parameterized`). A ring with a bond type outside the table has
`NaN` for the three values.
"""
struct RingHOMA{T <: AbstractFloat}
    ring::Vector{Int}
    homa::T
    en::T
    geo::T
    parameterized::Bool
end

# The optimal length (Å) and normalization constant α of a bond between elements `a` and `b`
# (T. M. Krygowski and H. Szatylowicz, ChemTexts 1, 12 (2015), Table 3, from T. M. Krygowski,
# J. Chem. Inf. Comput. Sci. 33, 70 (1993)); α is zero for a bond type outside the table.
function _homa_parameters(a::Int, b::Int)
    lo, hi = minmax(a, b)
    lo == 6 && hi == 6 && return (1.388, 257.7)
    lo == 6 && hi == 7 && return (1.334, 93.52)
    lo == 6 && hi == 8 && return (1.265, 157.38)
    lo == 6 && hi == 16 && return (1.677, 94.09)
    lo == 7 && hi == 7 && return (1.309, 130.33)
    lo == 7 && hi == 8 && return (1.248, 57.21)
    return (0.0, 0.0)
end

# Pairs of non-ghost atoms closer than 1.3 times the sum of their covalent radii.
function _default_bonds(atoms)
    bonds = Tuple{Int, Int}[]
    for i in eachindex(atoms), j in (i + 1):lastindex(atoms)
        a = atoms[i]
        b = atoms[j]
        (a.ghost || b.ghost) && continue
        r = (covalent_radius(element(a.Z)) + covalent_radius(element(b.Z))) * ANGSTROM_TO_BOHR
        norm(a.position - b.position) < 1.3 * r && push!(bonds, (i, j))
    end
    return bonds
end

# The bonds as sorted, distinct pairs, after checking each is two different atoms of the molecule.
function _checked_bonds(bonds, atoms)
    out = Tuple{Int, Int}[]
    for b in bonds
        length(b) == 2 || throw(ArgumentError(@msg("analysis: a bond is a pair of atom indices, got $(length(b)) entries")))
        i, j = Int(first(b)), Int(last(b))
        (i in eachindex(atoms) && j in eachindex(atoms)) ||
            throw(ArgumentError(@msg("analysis: bond ($i, $j) names an atom outside 1:$(length(atoms))")))
        i == j && throw(ArgumentError(@msg("analysis: bond ($i, $j) joins an atom to itself")))
        (atoms[i].ghost || atoms[j].ghost) && throw(ArgumentError(@msg("analysis: bond ($i, $j) has a ghost atom")))
        push!(out, minmax(i, j))
    end
    return unique!(sort!(out))
end

# Bond counts from atom `s` (-1 beyond `maxd` or unreachable), not using the bond (s, t).
function _distances(adj, s, t, maxd)
    d = fill(-1, length(adj))
    d[s] = 0
    queue = [s]
    head = 1
    while head <= length(queue)
        x = queue[head]
        head += 1
        d[x] < maxd || continue
        for y in adj[x]
            (x == s && y == t) && continue
            d[y] < 0 || continue
            d[y] = d[x] + 1
            push!(queue, y)
        end
    end
    return d
end

# Every shortest path from `x` to `t` along atoms with `ds[w] + dt[w] == total`, appended to `out`.
function _shortest_paths(out, adj, ds, dt, x, t, total, path)
    push!(path, x)
    if x == t
        push!(out, copy(path))
    else
        for y in adj[x]
            ds[y] == ds[x] + 1 && ds[y] + dt[y] == total && _shortest_paths(out, adj, ds, dt, y, t, total, path)
        end
    end
    pop!(path)
    return out
end

# The ring in the order that starts at its smallest atom and continues to the smaller neighbor.
function _canonical_ring(ring)
    n = length(ring)
    k = argmin(ring)
    nxt = ring[mod1(k + 1, n)]
    prv = ring[mod1(k - 1, n)]
    step = nxt < prv ? 1 : -1
    return [ring[mod1(k + step * (m - 1), n)] for m in 1:n]
end

"""
    homa(mol; bonds = nothing) -> Vector{RingHOMA}

The harmonic oscillator model of aromaticity of every smallest ring of 3 to 8 atoms of `mol`: for each
bond, every shortest ring through it. `bonds` is an iterable of pairs of atom indices; by default a
bond is a pair of non-ghost atoms closer than 1.3 times the sum of their covalent radii. The rings come
in lexicographic order of their atoms, independent of the order of the bonds. Each bond k of a ring has
Δₖ = √αₖ (R_opt,k − Rₖ) with the optimal length and normalization constant of its element pair and the length
in Å (CC, CN, CO, CS, NN and NO are parameterized); then `en` = (mean Δ)², `geo` = mean (Δₖ − mean Δ)²
and `homa` = 1 − `en` − `geo`. For a ring of one bond type these are the energetic and geometric
terms and the index of eqs. (1) to (4) of Krygowski and Szatylowicz (ChemTexts 1, 12 (2015)); for
several bond types `en` and `geo` are the squared mean and the variance of Δ. A ring with another bond
type is returned with `parameterized = false` and `NaN` values. Throws an `ArgumentError` for an atom
with a position that is not finite and for a bond that is not two different non-ghost atoms of the
molecule.
"""
function homa(mol::Molecule{T}; bonds = nothing) where {T}
    atoms = mol.atoms
    Base.require_one_based_indexing(atoms)
    for i in eachindex(atoms)
        all(isfinite, atoms[i].position) || throw(ArgumentError(@msg("analysis: atom $i has a position that is not finite")))
    end
    bl = isnothing(bonds) ? _default_bonds(atoms) : _checked_bonds(bonds, atoms)
    adj = [Int[] for _ in eachindex(atoms)]
    for (i, j) in bl
        push!(adj[i], j)
        push!(adj[j], i)
    end
    rings = Vector{Int}[]
    for (u, v) in bl
        du = _distances(adj, u, v, 7)
        dv = _distances(adj, v, u, 7)
        (du[v] < 0 || dv[u] < 0) && continue
        paths = _shortest_paths(Vector{Int}[], adj, du, dv, u, v, du[v], Int[])
        for p in paths
            push!(rings, _canonical_ring(p))
        end
    end
    unique!(sort!(rings))
    out = RingHOMA{T}[]
    for ring in rings
        n = length(ring)
        deltas = zeros(T, n)
        ok = true
        for k in 1:n
            a = atoms[ring[k]]
            b = atoms[ring[mod1(k + 1, n)]]
            ropt, alpha = _homa_parameters(a.Z, b.Z)
            alpha > 0 || (ok = false; break)
            deltas[k] = sqrt(T(alpha)) * (T(ropt) - norm(a.position - b.position) * T(BOHR_TO_ANGSTROM))
        end
        if ok
            m = sum(deltas) / n
            en = m^2
            geo = sum(d -> (d - m)^2, deltas) / n
            push!(out, RingHOMA{T}(ring, 1 - en - geo, en, geo, true))
        else
            push!(out, RingHOMA{T}(ring, T(NaN), T(NaN), T(NaN), false))
        end
    end
    return out
end
