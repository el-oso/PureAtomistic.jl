# Non-covalent interactions (NCI) from the reduced gradient of the density.

# Below this density the reduced gradient is not evaluated: it is NCI_TAIL there and sign(λ₂)ρ is 0, as in the oracle
# (src/analysis/nci.rs:301-309 at commit 8871d5f1).
const NCI_RHO = 1.0e-6
const NCI_TAIL = 100

"""
    NCIClass{T}

The selected points of one kind of interaction, from [`nci`](@ref), in atomic units:

- `kind`: `:attractive`, `:weak` or `:repulsive`;
- `points`, their grid indices, ascending;
- `volume`, their number times the volume of a grid cell, and `population`, the integral of ρ over it;
- `mean`, `minimum` and `maximum` of sign(λ₂)ρ over the points;
- `center`, the mean of their positions weighted with ρ (bohr).
"""
struct NCIClass{T <: AbstractFloat}
    kind::Symbol
    points::Vector{Int}
    volume::T
    population::T
    mean::T
    minimum::T
    maximum::T
    center::SVector{3, T}
end

"""
    NCIResult{T, G}

What [`nci`](@ref) returns: the `grid`, the fields `s` and `sign_rho` (sign(λ₂)ρ) with one value per grid point, the
indices `selected` of the selected points, ascending, and the `classes` that hold a point, in the order attractive,
weak, repulsive. The density of a selected point is `abs(sign_rho[i])`.
"""
struct NCIResult{T <: AbstractFloat, G <: AbstractFloat}
    grid::CubeGrid{G}
    s::Vector{T}
    sign_rho::Vector{T}
    selected::Vector{Int}
    classes::Vector{NCIClass{T}}
end

"""
    nci(fields::DensityFields, grid::CubeGrid; rho_range = (5e-4, 0.05), s_max = 0.8, classes = 0.01) -> NCIResult

The index of non-covalent interactions of the density `fields` on `grid`, from [`evaluate_density`](@ref) with
`derivatives = 2`: the reduced gradient

    s = |∇ρ| / (2 (3π²)^(1/3) ρ^(4/3))

and ρ with the sign of λ₂, the middle one of the eigenvalues λ₁ ≤ λ₂ ≤ λ₃ of the matrix of second derivatives of ρ
(E. R. Johnson et al., J. Am. Chem. Soc. 132, 6498 (2010), sections 2.1 and 2.3). λ₂ < 0 marks an attractive contact and
λ₂ > 0 a non-bonded one; λ₂ = 0 counts as positive. ρ is the total density: two spin densities are added.

A point is selected when ρ lies in `rho_range` and `s ≤ s_max`. The selected points form three classes: attractive where
sign(λ₂)ρ is below `-classes`, repulsive where it is above `classes`, and weak between, bounds included. The default
limits are those of the oracle (`src/analysis/nci.rs:73-83` and `:351-357` at commit 8871d5f1). It takes a margin of 4.0 bohr for this
analysis (`:240`), `cube_grid(mol; resolution, margin = 4.0)`; the default of [`cube_grid`](@ref) is 4.5.

Where ρ is below $(NCI_RHO), far from the molecule, `s` is set to $(NCI_TAIL) and sign(λ₂)ρ to 0, the values of the
oracle, and the point is never selected.

The result holds two values per grid point, 16 bytes in `Float64`, and two indices per selected point; `fields` holds 10
values per point and density. The integrals are formed in `Float64` or higher precision.

Throws an `ArgumentError` for fields without second derivatives and for limits that are not finite, negative or in the
wrong order, a `DimensionMismatch` for fields on another number of points, and a `NumericalError` where the density or
its derivatives are not finite.
"""
function nci(
        fields::DensityFields{T, N}, grid::CubeGrid{G}; rho_range::Tuple{Real, Real} = (5.0e-4, 0.05), s_max::Real = 0.8, classes::Real = 0.01,
    ) where {T, N, G}
    n = length(grid)
    length(fields.rho[1]) == n ||
        throw(DimensionMismatch(@msg("analysis: the grid has $n points but the density $(length(fields.rho[1])) values")))
    (size(fields.grad[1], 2) == n && size(fields.hess[1], 2) == n) ||
        throw(ArgumentError("analysis: the NCI index needs the gradient and the second derivatives of the density (derivatives = 2)"))
    lo, hi, smax, bound = T(rho_range[1]), T(rho_range[2]), T(s_max), T(classes)
    (0 <= lo <= hi && isfinite(hi)) ||
        throw(ArgumentError(@msg("analysis: the density range of the NCI index must be finite, ascending and not negative, got $(Float64(lo)) to $(Float64(hi))")))
    (isfinite(smax) && smax >= 0) || throw(ArgumentError(@msg("analysis: s_max must be finite and not negative, got $(Float64(smax))")))
    (isfinite(bound) && bound >= 0) || throw(ArgumentError(@msg("analysis: the class limit must be finite and not negative, got $(Float64(bound))")))
    s, sign_rho = fill(T(NCI_TAIL), n), zeros(T, n)
    selected, attractive, weak, repulsive = Int[], Int[], Int[], Int[]
    c = T(1 / (2 * cbrt(3 * Float64(pi)^2)))
    for i in eachindex(s, sign_rho)
        ρ = _spin_sum(fields.rho, i)
        ρ < T(NCI_RHO) && continue
        x = c * norm(_spin_column(fields.grad, i, Val(3))) / (ρ * cbrt(ρ))
        λ = _middle_eigenvalue(_spin_column(fields.hess, i, Val(6)))
        (isfinite(ρ) && isfinite(x) && isfinite(λ)) ||
            throw(NumericalError(@msg("analysis: the density or its derivatives at grid point $i are not finite")))
        v = λ < 0 ? -ρ : ρ
        s[i], sign_rho[i] = x, v
        (lo <= ρ <= hi && x <= smax) || continue
        push!(selected, i)
        push!(v < -bound ? attractive : v <= bound ? weak : repulsive, i)
    end
    found = NCIClass{T}[]
    for (kind, points) in ((:attractive, attractive), (:weak, weak), (:repulsive, repulsive))
        isempty(points) || push!(found, _nci_class(kind, points, sign_rho, grid))
    end
    return NCIResult{T, G}(grid, s, sign_rho, selected, found)
end

# Column `i` of a derivative field, summed over the spins.
_spin_column(v::NTuple{1, Matrix{T}}, i::Int, ::Val{K}) where {T, K} = SVector{K, T}(ntuple(c -> v[1][c, i], Val(K)))
_spin_column(v::NTuple{2, Matrix{T}}, i::Int, ::Val{K}) where {T, K} = SVector{K, T}(ntuple(c -> v[1][c, i] + v[2][c, i], Val(K)))

# The middle eigenvalue of the symmetric matrix with the elements xx, xy, xz, yy, yz, zz. `eigen` of a static 3 × 3 matrix
# is the symmetric QR iteration; its error was at most 3 eps times the Frobenius norm in 14000 matrices, degenerate ones
# included. `eigvals` takes the arc cosine of a determinant and loses half of the digits, 4e7 eps, where two eigenvalues
# nearly coincide, as next to the axis of a bond.
function _middle_eigenvalue(h::SVector{6, T}) where {T}
    xx, xy, xz, yy, yz, zz = h
    return eigen(Symmetric(SMatrix{3, 3, T, 9}(xx, xy, xz, xy, yy, yz, xz, yz, zz))).values[2]
end

# The class of the grid points `points`, at least one.
function _nci_class(kind::Symbol, points::Vector{Int}, sign_rho::Vector{T}, grid::CubeGrid) where {T}
    S = promote_type(T, Float64)
    total, signed, center = zero(S), zero(S), zero(SVector{3, S})
    low, high = T(Inf), T(-Inf)
    for i in points
        v = sign_rho[i]
        ρ = S(abs(v))
        total += ρ
        signed += v
        center += ρ * SVector{3, S}(gridpoint(grid, i))
        low, high = min(low, v), max(high, v)
    end
    dv = prod(SVector{3, S}(grid.step))
    return NCIClass{T}(kind, points, length(points) * dv, total * dv, signed / length(points), low, high, center / total)
end

"""
    promolecular_density(mol::Molecule, bs::BasisSet{T}) -> Tuple{Matrix{T}}

The density matrix over the AOs of `bs` of the promolecular density, the sum of the densities of the free atoms at their
positions (E. R. Johnson et al., J. Am. Chem. Soc. 132, 6498 (2010), section 4.3), as the tuple that
[`evaluate_density`](@ref) takes. The atoms are the neutral, spherical ones of
[`atomic_densities`](@ref QuantumEngine.SCF.atomic_densities), whatever the charge of `mol`, so its integral is the sum of
their electrons; the paper takes sums of exponentials fitted to free-atom densities of the local spin-density
approximation (section 3). Only the atoms are converged, not the
molecule. A ghost atom adds nothing. Throws the errors of `atomic_densities`.
"""
function promolecular_density(mol::Molecule, bs::BasisSet{T}) where {T}
    P = zeros(T, bs.nao, bs.nao)
    for (a, block) in pairs(atomic_densities(mol, bs))
        isempty(block) && continue
        own = _atom_basis(bs, a)[2]
        P[own, own] = block
    end
    return (P,)
end

"""
    write_nci_files(dir::AbstractString, result::NCIResult, mol::Molecule)

Write the three files of an NCI analysis into the existing directory `dir`, with the names and the layout of the oracle
(`src/analysis/nci.rs:104-158` and `:436-437` at commit 8871d5f1):

- `nci_rdg.cube` and `nci_sign_rho.cube`, the fields `s` and sign(λ₂)ρ as Gaussian cube files ([`write_cube`](@ref)); the subtitle of
  the second names the default class limits;
- `nci_scatter.dat`, two comment lines, then one line per selected point in the order of the grid: sign(λ₂)ρ, `s` and ρ in
  atomic units with 7 significant digits, and the position in Å with 4 decimals.

Throws a `SystemError` when a file cannot be written.
"""
function write_nci_files(dir::AbstractString, result::NCIResult, mol::Molecule)
    write_cube(
        joinpath(dir, "nci_rdg.cube"), mol, result.grid, result.s; title = "NCIPLOT: Reduced Density Gradient s(r)",
        subtitle = "Values represent RDG = 1/(2*(3pi^2)^1/3) * |grad rho| / rho^(4/3)",
    )
    write_cube(
        joinpath(dir, "nci_sign_rho.cube"), mol, result.grid, result.sign_rho; title = "NCIPLOT: Signed Density sign(lambda2)*rho(r)",
        subtitle = "Blue: sign(lambda2)*rho < -0.01 | Green: -0.01..0.01 | Red: > 0.01",
    )
    open(io -> _write_scatter(io, result), joinpath(dir, "nci_scatter.dat"), "w")
    return nothing
end

const _SCATTER_VALUE = Printf.Format("%.6e")
const _SCATTER_POSITION = Printf.Format("%10.4f")
# More than the longest line: three values and three finite positions of at most 320 characters each.
const _SCATTER_LINE = 1024

# The text of `nci_scatter.dat`, through one buffer that is written out when a further line might not fit.
function _write_scatter(io::Base.IO, result::NCIResult)
    write(io, "# NCIPLOT 2D Scatter Data\n")
    write(io, "# Columns: [1] sign(lambda2)*rho (a.u.)  [2] RDG s(r)  [3] rho(r)  [4] X (Ang)  [5] Y (Ang)  [6] Z (Ang)\n")
    text, scratch = Vector{UInt8}(undef, 64 * _SCATTER_LINE), zeros(UInt8, 512)
    pos = 0
    for i in result.selected
        v = Float64(result.sign_rho[i])
        for x in (v, Float64(result.s[i]), abs(v))
            pos = _put_value!(text, pos, x, scratch, _SCATTER_VALUE, 14)
            text[pos += 1] = UInt8(' ')
        end
        for x in gridpoint(result.grid, i)
            pos = Printf.format(text, pos + 1, _SCATTER_POSITION, Float64(x) * BOHR_TO_ANGSTROM) - 1
            text[pos += 1] = UInt8(' ')
        end
        # The space after the last number ends the line.
        text[pos] = UInt8('\n')
        if pos > length(text) - _SCATTER_LINE
            write(io, view(text, 1:pos))
            pos = 0
        end
    end
    write(io, view(text, 1:pos))
    return nothing
end
