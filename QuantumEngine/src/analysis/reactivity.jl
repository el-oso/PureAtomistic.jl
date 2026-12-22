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
# (T. M. Krygowski and H. Szatylowicz, ChemTexts 1, 12 (2015), doi:10.1007/s40828-015-0012-2,
# Table 3); α is zero for a bond type outside the table.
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

# The sorted vector `v` without repeated entries, in the memory of `v`.
function _drop_repeats(v)
    n = 0
    for x in v
        (iszero(n) || v[n] != x) && (n += 1; v[n] = x)
    end
    return resize!(v, n)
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
    return _drop_repeats(sort!(out))
end

# The neighbors of each of `n` atoms: those of atom `x` are `nbr[k]` for `k` in `start[x]:(start[x + 1] - 1)`.
function _neighbors(bonds, n::Int)
    start = zeros(Int, n + 2)
    for (i, j) in bonds
        start[i + 2] += 1
        start[j + 2] += 1
    end
    start[2] = 1
    for x in 3:(n + 2)
        start[x] += start[x - 1]
    end
    nbr = Vector{Int}(undef, 2 * length(bonds))
    for (i, j) in bonds
        nbr[start[i + 1]] = j
        start[i + 1] += 1
        nbr[start[j + 1]] = i
        start[j + 1] += 1
    end
    start[1] = 1
    return start, nbr
end

# The bond counts from atom `s` into `d`, without the bond (s, t), up to the one of `t`, which is returned: -1 when
# it is above `maxd`. A breadth-first search: when it reaches `t`, every atom closer to `s` has its count; the
# atoms not reached have -1. `queue` holds at least one entry per atom.
function _distances!(d::Vector{Int}, queue::Vector{Int}, start::Vector{Int}, nbr::Vector{Int}, s::Int, t::Int, maxd::Int)
    fill!(d, -1)
    d[s] = 0
    queue[1] = s
    head, tail = 1, 1
    while head <= tail
        x = queue[head]
        head += 1
        d[x] < maxd || return -1
        for k in start[x]:(start[x + 1] - 1)
            y = nbr[k]
            (x == s && y == t) && continue
            d[y] < 0 || continue
            d[y] = d[x] + 1
            y == t && return d[y]
            tail += 1
            queue[tail] = y
        end
    end
    return -1
end

# Every shortest path from atom `x` to the atom of count 0 along falling counts `d`, appended to `out`.
function _shortest_paths(out, start, nbr, d, x, path)
    push!(path, x)
    if iszero(d[x])
        push!(out, copy(path))
    else
        for k in start[x]:(start[x + 1] - 1)
            d[nbr[k]] == d[x] - 1 && _shortest_paths(out, start, nbr, d, nbr[k], path)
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
    n = length(atoms)
    start, nbr = _neighbors(bl, n)
    d, queue = zeros(Int, n), zeros(Int, n)
    paths, path = Vector{Int}[], Int[]
    for (u, v) in bl
        # A bond of an atom without another neighbor is in no ring.
        (start[u + 1] - start[u] > 1 && start[v + 1] - start[v] > 1) || continue
        _distances!(d, queue, start, nbr, u, v, 7) < 0 || _shortest_paths(paths, start, nbr, d, v, path)
    end
    rings = _drop_repeats(sort!(map(_canonical_ring, paths)))
    out = RingHOMA{T}[]
    deltas = zeros(T, 8)
    for ring in rings
        m = length(ring)
        ok = true
        for k in 1:m
            a = atoms[ring[k]]
            b = atoms[ring[mod1(k + 1, m)]]
            ropt, alpha = _homa_parameters(a.Z, b.Z)
            alpha > 0 || (ok = false; break)
            deltas[k] = sqrt(T(alpha)) * (T(ropt) - norm(a.position - b.position) * T(BOHR_TO_ANGSTROM))
        end
        if ok
            mean = zero(T)
            for k in 1:m
                mean += deltas[k] / m
            end
            geo = zero(T)
            for k in 1:m
                geo += (deltas[k] - mean)^2 / m
            end
            push!(out, RingHOMA{T}(ring, 1 - mean^2 - geo, mean^2, geo, true))
        else
            push!(out, RingHOMA{T}(ring, T(NaN), T(NaN), T(NaN), false))
        end
    end
    return out
end
