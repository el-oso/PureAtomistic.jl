"""
    AbstractReference

The spin treatment of a self-consistent field run: [`RestrictedReference`](@ref),
[`UnrestrictedReference`](@ref) or [`RestrictedOpenReference`](@ref). [`nspin`](@ref) gives the
number of spin channels.
"""
abstract type AbstractReference end

"""
    RestrictedReference()

A restricted reference: one set of orbitals, doubly occupied, and one total density.
"""
struct RestrictedReference <: AbstractReference end

"""
    UnrestrictedReference()

An unrestricted reference: separate α and β orbitals and densities.
"""
struct UnrestrictedReference <: AbstractReference end

"""
    nspin(ref::AbstractReference) -> Int

The number of spin channels a result of `ref` holds: 1 for a restricted reference, 2 for an
unrestricted or a restricted open-shell one (two densities of one set of orbitals).
"""
nspin(ref::AbstractReference) = ref isa UnrestrictedReference ? 2 : 1

"""
    EnergyComponents{T}(one_electron, coulomb, exchange, xc, hubbard, vdw, solvation, field,
                        entropy, nuclear)

The terms of a total energy in Ha. `entropy` is `−TS` (zero without smearing) and `nuclear` the
[`nuclear_repulsion`](@ref QuantumEngine.System.nuclear_repulsion) of the molecule, with the
interactions of its point charges with the nuclei and with each other. [`total`](@ref) sums them.
"""
struct EnergyComponents{T}
    one_electron::T
    coulomb::T
    exchange::T
    xc::T
    hubbard::T
    vdw::T
    solvation::T
    field::T
    entropy::T
    nuclear::T
end

"""
    total(e::EnergyComponents) -> T

The sum of the terms of `e`, added in field order.
"""
function total(e::EnergyComponents)
    s = e.one_electron + e.coulomb
    s += e.exchange
    s += e.xc
    s += e.hubbard
    s += e.vdw
    s += e.solvation
    s += e.field
    s += e.entropy
    s += e.nuclear
    return s
end

"""
    IterationRecord{T}(iter, energy, dE, commutator, dP, diis_used)

One iteration of a run: its 1-based number `iter`, the energy and its change `dE`, the commutator
norm, the largest density change `dP`, and whether DIIS extrapolated the Fock matrix.
"""
struct IterationRecord{T}
    iter::Int
    energy::T
    dE::T
    commutator::T
    dP::T
    diis_used::Bool
end

"""
    SCFResult{R, N, T}(reference, energy, iterations, density, fock, mo_coefficients, mo_energies,
                       occupations, n_alpha, n_beta, energy_components, history)
    SCFResult(reference, energy, iterations, density, …)

A converged self-consistent field run. `N = nspin(R())`: each of `density`, `fock`,
`mo_coefficients`, `mo_energies` and `occupations` holds one entry for a restricted reference (the
total density) and two for an unrestricted one (α, β). The matrices are `Matrix{T}` and the vectors
`Vector{T}`. `energy` is the total energy with the nuclear repulsion (the free energy under
smearing), `energy_components` its terms and `history` one [`IterationRecord`](@ref) per iteration.
The total, α and β densities are [`total_density`](@ref), [`alpha_density`](@ref) and
[`beta_density`](@ref). An `N` that does not match `R`, an array whose element type is not `T` or an
array with axes that do not start at 1 throws an `ArgumentError`. The second form
takes `R` from `reference`, `T` from `energy` and `N` from `density`.
"""
struct SCFResult{R <: AbstractReference, N, T <: AbstractFloat}
    reference::R
    energy::T
    iterations::Int
    density::NTuple{N, Matrix{T}}
    fock::NTuple{N, Matrix{T}}
    mo_coefficients::NTuple{N, Matrix{T}}
    mo_energies::NTuple{N, Vector{T}}
    occupations::NTuple{N, Vector{T}}
    n_alpha::Int
    n_beta::Int
    energy_components::EnergyComponents{T}
    history::Vector{IterationRecord{T}}
    function SCFResult{R, N, T}(
            reference, energy, iterations, density, fock, mo_coefficients, mo_energies, occupations,
            n_alpha, n_beta, energy_components, history,
        ) where {R <: AbstractReference, N, T <: AbstractFloat}
        k = nspin(R())
        if N != k
            name = String(nameof(R))
            article = first(name) in ('A', 'E', 'I', 'O', 'U') ? "an" : "a"
            what = k == 1 ? "matrix" : "matrices"
            throw(ArgumentError(@msg("scf: $(article) $(name) result holds $(k) $(what) per field, got $(N)")))
        end
        _check_arrays(density, T, "density")
        _check_arrays(fock, T, "fock")
        _check_arrays(mo_coefficients, T, "mo_coefficients")
        _check_arrays(mo_energies, T, "mo_energies")
        _check_arrays(occupations, T, "occupations")
        return new(
            reference, energy, iterations, density, fock, mo_coefficients, mo_energies, occupations,
            n_alpha, n_beta, energy_components, history,
        )
    end
end

# Each array of a result field holds T exactly (no silent change of precision) and has 1-based axes,
# as the `Matrix{T}` and `Vector{T}` copies the result stores do. `map` over the tuple checks each
# array with its own concrete type, so a field mixing array types stays type-stable.
function _check_arrays(t::Tuple, ::Type{T}, name::String) where {T}
    map(x -> _check_array(x, T, name), t)
    return nothing
end

function _check_array(x::AbstractArray, ::Type{T}, name::String) where {T}
    eltype(x) === T ||
        throw(ArgumentError(@msg("scf: SCFResult $(name) must hold $(nameof(T)) arrays, got $(nameof(eltype(x)))")))
    all(a -> first(a) == 1, axes(x)) || throw(ArgumentError(@msg("scf: SCFResult $(name) must have 1-based axes")))
    return nothing
end

function SCFResult(
        reference::R, energy::T, iterations, density::NTuple{N, AbstractMatrix}, fock, mo_coefficients,
        mo_energies, occupations, n_alpha, n_beta, energy_components, history,
    ) where {R <: AbstractReference, N, T <: AbstractFloat}
    return SCFResult{R, N, T}(
        reference, energy, iterations, density, fock, mo_coefficients, mo_energies, occupations,
        n_alpha, n_beta, energy_components, history,
    )
end

"""
    total_density(r::SCFResult) -> Matrix

The total density of `r`, a new matrix: the stored `P` of a restricted result, `Pα + Pβ` of an
unrestricted one.
"""
total_density(r::SCFResult{RestrictedReference}) = copy(r.density[1])
total_density(r::SCFResult{UnrestrictedReference}) = r.density[1] + r.density[2]

"""
    alpha_density(r::SCFResult) -> Matrix

The α density of `r`, a new matrix: `P / 2` for a restricted result, `Pα` for an unrestricted one.
"""
alpha_density(r::SCFResult{RestrictedReference}) = r.density[1] / 2
alpha_density(r::SCFResult{UnrestrictedReference}) = copy(r.density[1])

"""
    beta_density(r::SCFResult) -> Matrix

The β density of `r`, a new matrix: `P / 2` for a restricted result, `Pβ` for an unrestricted one.
"""
beta_density(r::SCFResult{RestrictedReference}) = r.density[1] / 2
beta_density(r::SCFResult{UnrestrictedReference}) = copy(r.density[2])

"""
    SCFSummary{T}(energy, iterations, n_alpha, n_beta, nspin, correlation_energy = 0, dispersion_energy = 0)

The scalar outcome of a run: the total energy, the number of iterations, the α and β electron
counts, the number of spin channels, the correlation energy added to the self-consistent
one (the scaled MP2 term of MP2 and of a double hybrid; zero for every other method) and the D3(BJ) energy of an input that asks for it. `energy`
includes both.
"""
struct SCFSummary{T}
    energy::T
    iterations::Int
    n_alpha::Int
    n_beta::Int
    nspin::Int
    correlation_energy::T
    dispersion_energy::T
end

SCFSummary{T}(energy, iterations, n_alpha, n_beta, nspin, correlation_energy = zero(T)) where {T} =
    SCFSummary{T}(energy, iterations, n_alpha, n_beta, nspin, correlation_energy, zero(T))

"""
    correlation_energy(result::SCFResult, c::NTuple{2, Float64}, mol, bs, aux, nworkers) -> T
    correlation_energy(result::SCFResult, kind::Input.MethodKind, mol, bs, aux, logger, nworkers, memory_limit_bytes) -> T

The correlation energy `c[1] E_os + c[2] E_ss` of the converged `result` in the basis `bs`, with
the auxiliary basis `aux`: the opposite-spin and same-spin parts of the density-fitted MP2 energy,
with the default frozen core of `mol`. `scf_from_input` calls it for MP2 and the double hybrids;
the methods are those of `QuantumEngine.Correlation`, which sits above `SCF`.

The second form is the correlation energy of the method `kind` (`RPA`, `BWS2`, `CCSD` or `CCSD_T`) on the orbitals of `result`; it writes the
energies to `logger`.
"""
function correlation_energy end
