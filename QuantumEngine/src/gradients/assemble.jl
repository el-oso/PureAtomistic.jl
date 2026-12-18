# The Hartree-Fock nuclear gradient of a converged SCF: the sum of the nuclear-repulsion,
# one-electron, Pulay and two-electron terms.

"""
    GradientWorkspace(mol, bs, builder; nworkers = 1, memory_limit_bytes = 512_000_000)

The workspace of [`gradient!`](@ref) for the converged SCF of the Fock builder `builder` (an
`HFBuilder` or an `RIBuilder`) of the molecule `mol` in the basis set `bs`: the one-electron
workspace, the two-electron workspace of the J/K path of `builder` (an `RIBuilder` takes
`memory_limit_bytes`), the exchange fraction of the builder and the buffers of the energy-weighted
density. `close` closes the workspaces. The `nworkers` threads are those of the one-electron terms;
the two-electron terms run on the thread that calls.

Throws an `ArgumentError` for a builder of any other type: the method decorators (fields, Hubbard
terms and the like) and the Kohn–Sham builder change the energy in ways the terms of this gradient do
not differentiate, and the gradient refuses them rather than return the Hartree–Fock gradient of a
different energy.
"""
struct GradientWorkspace{T <: AbstractFloat, O, W, M <: Molecule}
    mol::M
    one::O
    two::W
    a_x::T
    G::Matrix{T}
    P::Matrix{T}
    Wd::Matrix{T}
    Wb::Matrix{T}
    X::Matrix{T}
end

function GradientWorkspace(
        mol::Molecule, bs::BasisSet{T}, builder::Union{HFBuilder{T}, RIBuilder{T}}; nworkers::Integer = 1,
        memory_limit_bytes::Integer = 512_000_000
    ) where {T <: AbstractFloat}
    nat = length(mol.atoms)
    top = maximum(sh -> sh.atom, bs.shells; init = 0)
    top <= nat || throw(DimensionMismatch(@msg("gradients: the basis set has functions on atom $(top), above the $(nat) atoms of the molecule")))
    one = OneElectronGradientWorkspace(bs; nworkers)
    two = builder isa HFBuilder ? TwoElectronGradientWorkspace(builder, bs) :
        TwoElectronGradientWorkspace(builder, bs; memory_limit_bytes)
    n = bs.nao
    return GradientWorkspace{T, typeof(one), typeof(two), typeof(mol)}(
        mol, one, two, T(exact_exchange(builder)), zeros(T, nat, 3), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, 2n),
    )
end

function GradientWorkspace(::Molecule, ::BasisSet, builder::AbstractFockBuilder; kw...)
    throw(ArgumentError(@msg("gradients: the Hartree-Fock gradient supports the HFBuilder and RIBuilder, not a $(nameof(typeof(builder)))")))
end

function Base.close(ws::GradientWorkspace)
    close(ws.one)
    close(ws.two)
    return nothing
end

_electron_counts(scf::SCFResult{R, 1}) where {R} = (scf.n_alpha + scf.n_beta,)
_electron_counts(scf::SCFResult{R, 2}) where {R} = (scf.n_alpha, scf.n_beta)

# `scf.density` summed over the spin channels, and the energy-weighted density of every channel, into
# `ws.P` and `ws.Wd`. The electron count each channel's occupations must sum to is set by the reference.
function _total_densities!(ws::GradientWorkspace{T}, scf::SCFResult{R, N}) where {T, R, N}
    fill!(ws.P, zero(T))
    fill!(ws.Wd, zero(T))
    counts = _electron_counts(scf)
    for s in 1:N
        _accumulate!(ws.P, scf.density[s])
        energy_weighted_density!(ws.Wb, ws.X, scf.mo_coefficients[s], scf.mo_energies[s], scf.occupations[s], counts[s])
        _accumulate!(ws.Wd, ws.Wb)
    end
    return nothing
end

function _accumulate!(A::Matrix{T}, B::Matrix{T}) where {T}
    for i in eachindex(A, B)
        A[i] += B[i]
    end
    return nothing
end

# The component `c` (`3 × natom`) gets the transpose of `G` and the total gains it.
function _store!(total::Matrix{T}, c::Matrix{T}, G::Matrix{T}) where {T}
    for A in axes(G, 1), k in 1:3
        c[k, A] = G[A, k]
        total[k, A] += G[A, k]
    end
    return nothing
end

"""
    gradient!(res::GradientResult, ws::GradientWorkspace, scf::SCFResult) -> res

Overwrite `res` with the Hartree–Fock gradient (Ha/bohr, `3 × natom`) of the converged `scf`: its
`total` and the components `nuclear`, `one_electron`, `pulay` and `two_electron`; the others are
zero. The one-electron term uses the total density, the Pulay term the energy-weighted density
`Σ_σ Σ_i n_i ε_i C_i C_iᵀ` of the stored orbital energies and occupations (so a run with a level
shift or smearing is differentiated with the energies it stored), and the two-electron term the
J/K path of the builder. Every term is added to one atom and subtracted from another, so the rows of
`total` sum to zero up to rounding.

Throws an `ArgumentError` when the occupations of a spin channel do not sum to its electron count,
and a `DimensionMismatch` for a `res` or an `scf` of another size.
"""
function gradient!(res::GradientResult{T}, ws::GradientWorkspace{T}, scf::SCFResult{R, N, T}) where {T, R, N}
    nat = length(ws.mol.atoms)
    size(res.total) == (3, nat) ||
        throw(DimensionMismatch(@msg("gradients: res must be 3 × $(nat), got $(size(res.total, 1)) × $(size(res.total, 2))")))
    size(scf.density[1]) == size(ws.P) ||
        throw(DimensionMismatch(@msg("gradients: the SCF result is for $(size(scf.density[1], 1)) basis functions, the workspace for $(size(ws.P, 1))")))
    _total_densities!(ws, scf)
    fill!(res.total, zero(T))
    fill!(res.components.xc, zero(T))
    fill!(res.components.xc_weight, zero(T))
    G = ws.G
    fill!(G, zero(T))
    nuclear_repulsion_gradient!(G, ws.mol)
    _store!(res.total, res.components.nuclear, G)
    fill!(G, zero(T))
    one_electron_gradient!(G, ws.one, ws.P, ws.mol)
    _store!(res.total, res.components.one_electron, G)
    fill!(G, zero(T))
    pulay_gradient!(G, ws.one, ws.Wd)
    _store!(res.total, res.components.pulay, G)
    fill!(G, zero(T))
    two_electron_gradient!(G, ws.two, scf, ws.a_x)
    _store!(res.total, res.components.two_electron, G)
    return res
end

"""
    gradient(mol, bs, scf, builder; nworkers = 1, memory_limit_bytes = 512_000_000) -> GradientResult

The Hartree–Fock gradient of the converged `scf` of `builder`, on a workspace that the call opens and
closes; see [`gradient!`](@ref).
"""
function gradient(mol::Molecule, bs::BasisSet{T}, scf::SCFResult, builder; kw...) where {T}
    ws = GradientWorkspace(mol, bs, builder; kw...)
    try
        res = GradientResult{T}(length(mol.atoms))
        return gradient!(res, ws, scf)
    finally
        close(ws)
    end
end
