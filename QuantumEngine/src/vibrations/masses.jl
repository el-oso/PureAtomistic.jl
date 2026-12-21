"""
    masses(mol; average = false) -> Vector{T}

The atomic masses of `mol` in amu: the mass of each atom (`Atom.mass`, the most abundant isotope
unless the atom was built with another), or with `average = true` the standard atomic weight of
its element, `Units.element(Z).mass_average`. Throws an `ArgumentError` for a ghost atom, which
has no mass.
"""
function masses(mol::Molecule{T}; average::Bool = false) where {T}
    atoms = mol.atoms
    m = Vector{T}(undef, length(atoms))
    for (c, i) in enumerate(eachindex(atoms))
        a = atoms[i]
        a.ghost && throw(ArgumentError(@msg("vibrations: atom $(c) is a ghost and has no mass")))
        m[c] = average ? T(Units.element(a.Z).mass_average) : a.mass
    end
    return m
end

"""
    principal_moments(mol, m) -> SVector{3, T}

The principal moments of inertia of `mol` for the atomic masses `m` (amu), ascending, in amu bohr²,
about the center of mass of `m`.
"""
function principal_moments(mol::Molecule{T}, m::AbstractVector) where {T}
    atoms = mol.atoms
    length(m) == length(atoms) ||
        throw(DimensionMismatch(@msg("vibrations: $(length(m)) masses for $(length(atoms)) atoms")))
    M = zero(T)
    c = zero(SVector{3, T})
    for (j, i) in enumerate(eachindex(atoms))
        w = T(m[firstindex(m) + j - 1])
        M += w
        c += w * atoms[i].position
    end
    c /= M
    xx = yy = zz = xy = xz = yz = zero(T)
    for (j, i) in enumerate(eachindex(atoms))
        w = T(m[firstindex(m) + j - 1])
        r = atoms[i].position - c
        xx += w * (r[2]^2 + r[3]^2)
        yy += w * (r[1]^2 + r[3]^2)
        zz += w * (r[1]^2 + r[2]^2)
        xy -= w * r[1] * r[2]
        xz -= w * r[1] * r[3]
        yz -= w * r[2] * r[3]
    end
    I = SMatrix{3, 3, T}(xx, xy, xz, xy, yy, yz, xz, yz, zz)
    return SVector{3, T}(sort(eigvals(Symmetric(I))))
end

"""
    _islinear(moments, linear_tol) -> Bool

Whether a molecule with the ascending principal `moments` is linear: the smallest moment is at most
`linear_tol` times the largest. A single atom (all moments zero) is not linear and has no rotation.
"""
_islinear(moments, linear_tol) = moments[3] > 0 && moments[1] <= linear_tol * moments[3]
