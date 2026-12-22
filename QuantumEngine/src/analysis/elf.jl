# The electron localization function (ELF), the core radii of the atoms and the basins of its maxima.

# Below this density the ratio D/D_h consists of rounding errors.
const ELF_RHO = 1.0e-10

"""
    elf(fields::DensityFields{T, 1}; damping = nothing) -> Vector{T}
    elf(fields::DensityFields{T, 2}; damping = nothing) -> NTuple{2, Vector{T}}

The electron localization function at every point of `fields`, from [`evaluate_density`](@ref) with
`derivatives = 1` (or 2) and `tau = true`: one field for a total density, and the fields of the α and the β
electrons for two spin densities. It lies in [0, 1] and is 1/2 for the uniform electron gas.

For the total density of a closed shell

    ELF = 1 / (1 + (D/D_h)²),   D = τ - |∇ρ|²/(8ρ),   D_h = (3/10) (3π²)^(2/3) ρ^(5/3)

(J. K. Desmarais, G. Vignale, K. Bencheikh, A. Erba and S. Pittalis, arXiv:2405.15530, eqs. (2) and (3)), and for the
density `ρ_σ` of one spin

    D_σ = τ_σ - |∇ρ_σ|²/(8ρ_σ),   D_h,σ = (3/10) (6π²)^(2/3) ρ_σ^(5/3)

(eq. (1) there, whose `D_σ` and `D_σ^unif` are both twice these). A closed shell given as two equal spin densities
has the same field in both.

The value is 0 where `ρ`, or `2ρ_σ` for one spin, is below $(ELF_RHO): `D/D_h` is a ratio of rounding errors
there. In exact arithmetic `D` is not negative, and it is 0 where one orbital holds all electrons of a spin.
A `D` that is negative by at most `sqrt(eps(T)) (τ + D_h)` is taken as rounding and set to 0; a more negative one
throws a `NumericalError`. That happens when `ρ`, `∇ρ` and `τ` are not those of one density, and also close to a
nodal surface of a single orbital, where `ρ` is a small sum of cancelling terms: for one p-type orbital of oxygen
in STO-3G, seen at densities up to 1.5e-9 in `Float64` and 4.1e-5 in `Float32`. Rounding errors that make `D`
positive stay in the value: for H2 it is 1 within 1e-10 in `Float64`, and in `Float32` it falls to 0.98 at low
densities.

`damping = d` multiplies the values by `1 - exp(-(ρ/d)²)` with the total density `ρ`, also for two spin densities; it
removes the high values of the tails, where one orbital dominates. `damping = 0.002` is the factor of the
oracle (`src/analysis/elf.rs:166-198` at commit 8871d5f1). The oracle takes a margin of 4.0 bohr for this analysis (`:121`),
`cube_grid(mol; resolution, margin = 4.0)`; the default of [`cube_grid`](@ref) is 4.5.

Throws an `ArgumentError` for fields without ∇ρ or τ and for a `damping` that is not finite and positive.
"""
elf(fields::DensityFields{T, 1}; damping::Union{Nothing, Real} = nothing) where {T} = _elf_fields(fields, damping)[1]
elf(fields::DensityFields{T, 2}; damping::Union{Nothing, Real} = nothing) where {T} = _elf_fields(fields, damping)

# The field of each density of `fields`.
function _elf_fields(fields::DensityFields{T, N}, damping::Union{Nothing, Real}) where {T, N}
    n = length(fields.rho[1])
    (size(fields.grad[1], 2) == n && length(fields.tau[1]) == n) ||
        throw(ArgumentError("analysis: the electron localization function needs the gradient and the kinetic-energy density (derivatives = 1, tau = true)"))
    values = map((ρ, g, τ) -> _elf(ρ, g, τ, T(N)), fields.rho, fields.grad, fields.tau)
    damping === nothing && return values
    d = T(damping)
    (isfinite(d) && d > 0) || throw(ArgumentError(@msg("analysis: the damping density must be finite and positive, got $(Float64(damping))")))
    for v in values, i in eachindex(v)
        v[i] *= -expm1(-(_spin_sum(fields.rho, i) / d)^2)
    end
    return values
end

# The function of one density, whose values times `s` are those of the closed shell with the same ratio D/D_h: `s` is 1
# for the total density of a closed shell and 2 for the density of one spin.
function _elf(ρ::Vector{T}, g::Matrix{T}, τ::Vector{T}, s::T) where {T}
    c = T(3 * cbrt(3 * Float64(pi)^2)^2 / 10)
    v = zeros(T, length(ρ))
    for i in eachindex(v, ρ, τ)
        n, t = s * ρ[i], s * τ[i]
        n < T(ELF_RHO) && continue
        D = t - s^2 * (g[1, i]^2 + g[2, i]^2 + g[3, i]^2) / (8 * n)
        Dh = c * n * cbrt(n)^2
        if D < 0
            bound = sqrt(eps(T)) * (t + Dh)
            -D <= bound ||
                throw(NumericalError(@msg("analysis: the excess kinetic-energy density $(Float64(D)) at point $i is negative beyond the rounding bound $(Float64(bound))")))
            D = zero(T)
        end
        v[i] = 1 / (1 + (D / Dh)^2)
    end
    return v
end

# A shell boundary of the free atom is a minimum of its function below the value of the uniform electron gas.
const ELF_BOUNDARY = 0.5
# The radii at which the free atom is searched (bohr): the step and the end. The largest core radius up to Ar is
# 2.5 bohr (Na).
const RADIAL_STEP = 0.005
const RADIAL_END = 10.0

"""
    core_radii(mol::Molecule, bs::BasisSet{T}) -> Vector{T}

For every atom of `mol`, the radius (bohr) within which [`elf_basins`](@ref) counts the maxima of the electron
localization function as its core; 0 for H, He and ghost atoms, which have none. It is the radius of the outermost
minimum of the function of the spherical free atom in the basis functions of `bs` on that atom
([`atomic_densities`](@ref QuantumEngine.SCF.atomic_densities)), the boundary between its valence shell and the
shells inside.

Only minima below 1/2 count: a boundary between shells is less localized than the uniform electron gas. In the tail
of Li, Be and Na and next to a nucleus one orbital holds nearly all of the density, and the function has ripples just
below 1, at 0.9998 and above; the minima between shells are at 0.254 or below. A boundary also has a shell outside it,
so more than half an electron must be there: with the diffuse functions of 6-311++G** the function has a minimum below 1/2
in the tail of S and Cl, at 8.8 and 7.6 bohr, with 0.004 electrons outside.

This rule is not from a source. It was checked for Li to Ar in 6-31G, def2-SVP, def2-TZVP, cc-pVTZ, STO-3G,
aug-cc-pVDZ, aug-cc-pVTZ and 6-311++G**: the free atom has 2.01 to 2.18 electrons inside the radius for Li to Ne, and
9.85 to 10.11 for Na to Ar.

Throws an `ArgumentError` for an atom above Ar, where the rule was not checked, for a basis with fewer s shells than the
atom has occupied s subshells, as one made for an effective core potential, and when the electrons inside the radius
differ from 2 (Li to Ne) or 10 (Na to Ar) by more than 1/2.
"""
function core_radii(mol::Molecule, bs::BasisSet{T}) where {T}
    for (a, atom) in pairs(mol.atoms)
        (atom.ghost || atom.Z <= 2) && continue
        atom.Z <= 18 ||
            throw(ArgumentError(@msg("analysis: the core radius of atom $a (Z = $(atom.Z)) is not defined: the rule for ELF cores was checked up to Ar (Z = 18) only")))
        count(s -> s.atom == a && s.l == 0, bs.shells) >= (atom.Z <= 10 ? 2 : 3) ||
            throw(ArgumentError(@msg("analysis: the basis functions of atom $a (Z = $(atom.Z)) do not describe its core: the rule for ELF cores was checked for all-electron basis sets only, not for those of an effective core potential")))
    end
    radii = zeros(T, length(mol.atoms))
    all(atom -> atom.ghost || atom.Z <= 2, mol.atoms) && return radii
    densities = atomic_densities(mol, bs)
    for (a, atom) in pairs(mol.atoms)
        (atom.ghost || atom.Z <= 2) && continue
        # Atoms of one element with the same shells share one matrix.
        b = findfirst(P -> P === densities[a], densities)
        if b !== nothing && b < a
            radii[a] = radii[b]
            continue
        end
        radius, electrons = _core_radius(densities[a], bs, a, atom.Z, atom.position)
        expected = atom.Z <= 10 ? 2 : 10
        abs(electrons - expected) <= 0.5 ||
            throw(ArgumentError(@msg("analysis: the free atom $a (Z = $(atom.Z)) has $(electrons) electrons inside its outermost shell boundary at $(Float64(radius)) bohr, not about $expected: the rule for ELF cores was not checked for such a basis")))
        radii[a] = radius
    end
    return radii
end

# The radius of the outermost shell boundary of the free atom `a` (number `Z`) at `center` with the density matrix `P` over its
# own functions, and the electrons inside it; 0 and 0 without a boundary.
function _core_radius(P::Matrix{T}, bs::BasisSet{T}, a::Int, Z::Int, center::SVector{3}) where {T}
    r = T[k * RADIAL_STEP for k in 1:round(Int, RADIAL_END / RADIAL_STEP)]
    X = zeros(T, 3, length(r))
    for k in eachindex(r)
        X[1, k], X[2, k], X[3, k] = center[1], center[2], center[3] + r[k]
    end
    fields = evaluate_density((P,), _atom_basis(bs, a)[1], X; derivatives = 1, tau = true)
    v = elf(fields)
    radius, electrons, inside = zero(T), 0.0, 0.0
    for k in 2:(length(r) - 1)
        inside += 4 * Float64(pi) * RADIAL_STEP * r[k]^2 * fields.rho[1][k]
        # A boundary has a shell outside it, which holds more than half an electron.
        0 < v[k] < ELF_BOUNDARY && v[k] < v[k - 1] && v[k] <= v[k + 1] && Z - inside > 0.5 && ((radius, electrons) = (r[k], inside))
    end
    return radius, electrons
end

"""
    ELFBasin{T}

One basin of the electron localization function, from [`elf_basins`](@ref):

- `kind`, `:core` for the core of an atom and `:valence` otherwise;
- `synaptic`, the atoms it belongs to, ascending: the atom of a core, the atoms whose nuclei the basin holds and, for a
  valence basin, also those of the core basins it touches. Their number is the synaptic order: 1 for a lone pair, 2
  for a two-center bond;
- `population`, the integral of the total density over it, and `volume` (atomic units);
- `attractor`, the grid point of its maximum (bohr), and `maximum`, the value there.
"""
struct ELFBasin{T <: AbstractFloat}
    kind::Symbol
    synaptic::Vector{Int}
    population::T
    volume::T
    attractor::SVector{3, T}
    maximum::T
end

"""
    elf_basins(field, fields::DensityFields, grid::CubeGrid, mol::Molecule, bs, radii; raw = false, rho_floor = 1e-3, nworkers = 1, logger = <standard error>)
        -> (; basins, grid_total, total, electrons)

The basins of the maxima of `field`, an electron localization function on `grid` from [`elf`](@ref), by the near-grid
method of [`grid_partition`](@ref), in the order of the first maximum of each: `basins`, a vector of [`ELFBasin`](@ref). `fields` is the density on the same
grid, and `radii` are the [`core_radii`](@ref) of the atoms. A point belongs to no basin where the total density is
below `rho_floor`, or where `field` is 0.

The core of an atom with a core radius is one basin. It joins the basin that holds the nucleus and all those whose
maxima are closer to it than its core radius and closer to it than to any other nucleus, so the inner shells of a
third-row atom are together. The nucleus itself counts because the maximum of a plateau can be anywhere on it: Li⁺ is
one core. The nearest nucleus counts because the core radius is that of the neutral atom, 2.44 bohr for Na in 6-31G, and
the lone pairs of a close neighbor could lie inside it. In NaF (3.64 bohr), LiF (1.56 Å), MgO (1.75 Å) and NaCl
(2.36 Å) in 6-31G at 0.10 bohr none do, and the basins are the same without this condition.

Every other basin is a valence basin. A nucleus lies in the basin of the grid point nearest to it, and ghost atoms are
no nuclei. A valence basin touches a core when a point of one is among the 26 neighbors of a point of the other; one
that holds a proton also belongs to that atom.

For an open shell `field` is the function of one spin, `elf(fields)[1]` or `elf(fields)[2]`, and the basins are those
of that spin; the density floor and the populations are still those of the total density. With the density of that
spin alone as `fields`, a `DensityFields{T, 1}`, they are those of its electrons; this needs `raw = true`, since the correction
below is that of the total density. The core radii are those of the
total density. The fields of both spins were checked for the atoms Li, Na and Cl, OH and O2 in 6-31G at 0.10 bohr: every
atom from Li on has one core, with the electrons of its inner shells. The β field of Li is one core that also holds
the density of the outer α electron, and that of Na has no valence basin either.

Maxima of the grid that are neighbors (of 26) make one basin, over each connected set of them, as on a plateau or for
a maximum midway between two grid points. Its attractor is the highest of these points, the first in the order of the
grid among equal ones, so on a plateau the position is arbitrary: H2, whose function is 1 everywhere, is one basin.

Unless `raw`, the populations are corrected for the error of the sum over the grid next to every nucleus, as those of
[`basin_properties`](@ref) are, in the basin that holds the nucleus: the core of an atom that has one, and a valence basin for H. The
volumes are not. `grid_total`, `total` and `electrons` are those of `basin_properties` too: the sum of the density over the grid, the same
with the corrections, and the number of electrons, with the same warning to `logger` when electrons are missing.

What to know when reading the result:

- The lone pairs of a linear molecule have a ring of maxima, which need not touch on a grid. Each piece is then a
  basin of its own, and their number depends on the grid: HF in 6-31G has 22 basins at 0.10 bohr, 20 of them such pieces.
- With `raw` sums the core of a third-row atom holds a wrong number of electrons, too many or too few as the points of the grid lie: that of Cl in
  HCl (6-31G) 18.73 or 9.41 at 0.15 bohr, 12.15 at 0.10, and 10.03 or 10.23 at 0.07.
  Corrected it holds 10.07 to 10.09 at every spacing from 0.15 to 0.07, and that of S in H2S 10.06 to 10.07.
- Where one orbital of a spin holds nearly all of the density, the function is 1 up to rounding, and points that are equal but do
  not touch are basins of their own: the α field of the Li atom has 856 of them in its tail, with 0.66 electrons together.
- In LiH/6-31G at 0.10 bohr a basin of 0.04 electrons, 0.9 bohr from Li, is part of the core of Li.
- The density floor can create maxima of its own on the surface where the density reaches it.

Throws a `DimensionMismatch` for a `field` or density of another length than the grid or `radii` that are not one per
atom, and an `ArgumentError` for a `rho_floor` that is negative or not finite, a nucleus outside the grid, a `field`
that is not finite and `nworkers` below 1. Unless `raw`, also the errors of the correction, listed there.
"""
function elf_basins(
        field::AbstractVector{T}, fields::DensityFields{T}, grid::CubeGrid, mol::Molecule, bs::BasisSet, radii::AbstractVector{<:Real};
        raw::Bool = false, rho_floor::Real = 1.0e-3, nworkers::Integer = 1, logger::Logger = Logger(Core.stderr, devnull),
    ) where {T <: AbstractFloat}
    f = _on_grid(T, field, grid, "field")
    length(fields.rho[1]) == length(grid) ||
        throw(DimensionMismatch(@msg("analysis: the density has $(length(fields.rho[1])) points, but the grid has $(length(grid))")))
    axes(radii) == axes(mol.atoms) ||
        throw(DimensionMismatch(@msg("analysis: the ELF basins need one core radius per atom, got $(length(radii)) for $(length(mol.atoms)) atoms")))
    (isfinite(rho_floor) && rho_floor >= 0) ||
        throw(ArgumentError(@msg("analysis: the density floor must be finite and not negative, got $(Float64(rho_floor))")))
    mask = Bool[_spin_sum(fields.rho, i) >= rho_floor && f[i] != 0 for i in eachindex(f)]
    grid_labels, grid_maxima = grid_partition(f, grid, :near_grid; mask, nworkers)
    joined, tops = _join_maxima(f, grid_labels, grid_maxima, grid.n)
    owner = [_core_atom(gridpoint(grid, i), mol, radii) for i in tops]
    for (a, atom) in pairs(mol.atoms)
        (atom.ghost || radii[a] <= 0) && continue
        l = joined[_nearest_point(grid, atom.position, a)]
        l > 0 && (owner[l] = a)
    end
    labels, maxima, cores = _merge_cores(f, joined, tops, owner, length(mol.atoms))
    core = cores .> 0
    held = [a > 0 ? [a] : Int[] for a in cores]
    for (a, atom) in pairs(mol.atoms)
        atom.ghost && continue
        l = labels[_nearest_point(grid, atom.position, a)]
        l == 0 || a in held[l] || push!(held[l], a)
    end
    S = promote_type(T, Float64)
    population, points = zeros(S, length(maxima)), zeros(Int, length(maxima))
    for i in eachindex(labels)
        l = labels[i]
        l == 0 && continue
        population[l] += _spin_sum(fields.rho, i)
        points[l] += 1
    end
    synaptic = _synaptic_atoms(held, core, labels, grid.n)
    dv = prod(SVector{3, S}(grid.step))
    errors = raw ? zeros(length(mol.atoms)) : _checked_errors(mol, bs, grid, nworkers)
    corrections = _basin_errors(errors, labels, grid, mol, length(maxima))
    basins = [
        ELFBasin{T}(core[l] ? :core : :valence, synaptic[l], population[l] * dv + corrections[l], points[l] * dv, gridpoint(grid, i), f[i])
            for (l, i) in pairs(maxima)
    ]
    grid_total = _grid_total(fields, dv)
    total = grid_total + sum(errors)
    _warn_missing(logger, fields, mol, total, raw)
    return (; basins, grid_total = T(grid_total), total = T(total), electrons = nelectrons(mol))
end

# The atom whose nucleus is the nearest to `r`, when `r` lies within its core radius, and 0 otherwise.
function _core_atom(r::SVector{3}, mol::Molecule, radii::AbstractVector{<:Real})
    best = 0
    for (a, atom) in pairs(mol.atoms)
        atom.ghost && continue
        (best == 0 || norm(r - atom.position) < norm(r - mol.atoms[best].position)) && (best = a)
    end
    return best > 0 && norm(r - mol.atoms[best].position) < radii[best] ? best : 0
end

# Merges the basins with the same atom in `owner` (0 for a valence basin) into one. Returns the new labels, the highest
# maximum of each basin and its entry of `owner`.
function _merge_cores(f::Vector{T}, labels::Vector{Int32}, maxima::Vector{Int}, owner::Vector{Int}, natoms::Int) where {T}
    group, basin = zeros(Int32, length(maxima)), zeros(Int, natoms)
    tops, cores = Int[], Int[]
    for (l, i) in pairs(maxima)
        a = owner[l]
        if a > 0 && basin[a] > 0
            f[i] > f[tops[basin[a]]] && (tops[basin[a]] = i)
        else
            push!(tops, i)
            push!(cores, a)
            a > 0 && (basin[a] = length(tops))
        end
        group[l] = a > 0 ? basin[a] : length(tops)
    end
    return Int32[l == 0 ? 0 : group[l] for l in labels], tops, cores
end

# Joins maxima that are neighbors on the grid (of 26) into one basin, over each connected set. Returns the new labels and the
# highest point of each set, the first of equal ones.
function _join_maxima(f::Vector{T}, labels::Vector{Int32}, maxima::Vector{Int}, n::NTuple{3, Int}) where {T}
    group = zeros(Int32, length(maxima))
    tops, stack = Int[], Int[]
    for m in eachindex(maxima)
        group[m] == 0 || continue
        push!(tops, maxima[m])
        g = length(tops)
        group[m] = g
        push!(stack, m)
        while !isempty(stack)
            i = maxima[pop!(stack)]
            (f[i], -i) > (f[tops[g]], -tops[g]) && (tops[g] = i)
            x = _grid_indices(n, i)
            for a in _around(x[1], n[1]), b in _around(x[2], n[2]), c in _around(x[3], n[3])
                q = _grid_number(n, SVector(a, b, c))
                l = labels[q]
                (l > 0 && maxima[l] == q && group[l] == 0) || continue
                group[l] = g
                push!(stack, l)
            end
        end
    end
    return Int32[l == 0 ? 0 : group[l] for l in labels], tops
end

# The atoms each basin belongs to: those whose nuclei it holds, `held`, and for a valence basin those of the core
# basins with a point next to one of its own.
function _synaptic_atoms(held::Vector{Vector{Int}}, core::AbstractVector{Bool}, labels::Vector{Int32}, n::NTuple{3, Int})
    atoms = map(copy, held)
    for i in eachindex(labels)
        k = labels[i]
        (k > 0 && core[k]) || continue
        x = _grid_indices(n, i)
        for a in _around(x[1], n[1]), b in _around(x[2], n[2]), c in _around(x[3], n[3])
            l = labels[_grid_number(n, SVector(a, b, c))]
            (l == 0 || core[l]) || union!(atoms[l], held[k])
        end
    end
    foreach(sort!, atoms)
    return atoms
end

# The number of the grid point nearest to the nucleus of atom `a` at `r`.
function _nearest_point(grid::CubeGrid, r::SVector{3}, a::Int)
    x = round.((r - grid.origin) ./ grid.step)
    all(0 .<= x .< SVector(grid.n)) || throw(ArgumentError(@msg("analysis: the nucleus of atom $a is outside the grid")))
    return _grid_number(grid.n, unsafe_trunc.(Int, x))
end
