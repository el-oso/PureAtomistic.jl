# The solvation decorator of a method: a polarizable continuum around the molecule.

"""
    SolvationOptions(; model = :none, epsilon, cavity = CavityOptions(), solvent = <water>, solvent_radius = 0.4 Å)

The solvation model of [`WithSolvation`](@ref):

- `model = :cpcm`: the conductor-like polarizable continuum [`CPCM`](@ref QuantumEngine.Solvation.CPCM) of relative
  permittivity `epsilon` (above 1; `Inf` for a conductor; 78.39 when not given) outside the cavity described by
  [`cavity`](@ref QuantumEngine.Solvation.CavityOptions);
- `model = :smd`: the SMD model of [`solvent`](@ref QuantumEngine.Input.Solvent): the same continuum, with the
  permittivity of the solvent when `epsilon` is not given, on the Coulomb radii of the model in that solvent, and the surface term
  [`smd_surface_term`](@ref QuantumEngine.Solvation.smd_surface_term) with the `solvent_radius` in bohr. Of `cavity` it takes the
  `order` and the `switching`;
- `model = :none`: no solvent.

Throws an `ArgumentError` for another model, an `epsilon` that is not above 1, a `solvent_radius` that is negative or not finite and, for `:smd`, a cavity with a vector of radii.
"""
struct SolvationOptions
    model::Symbol
    epsilon::Float64
    cavity::CavityOptions
    solvent::Solvent
    solvent_radius::Float64
    function SolvationOptions(model::Symbol, epsilon::Real, cavity::CavityOptions, solvent::Solvent, solvent_radius::Real)
        model === :none || model === :cpcm || model === :smd ||
            throw(ArgumentError(@msg("solvation: the model must be :none, :cpcm or :smd, got :$(model)")))
        epsilon > 1 ||
            throw(ArgumentError(@msg("solvation: epsilon must be above 1 (Inf for a conductor), got $(Float64(epsilon))")))
        0 <= solvent_radius < Inf ||
            throw(ArgumentError(@msg("solvation: the solvent radius must be finite and not negative, got $(Float64(solvent_radius))")))
        return new(model, epsilon, model === :smd ? _smd_cavity(cavity, solvent) : cavity, solvent, solvent_radius)
    end
end

function _smd_cavity(cavity::CavityOptions, solvent::Solvent)
    cavity.radii === :given && throw(ArgumentError("solvation: the SMD model has radii of its own; give the cavity no vector of radii"))
    return CavityOptions(; radii = :smd, cavity.order, cavity.switching, acidity = solvent.alpha)
end

SolvationOptions(;
    model::Symbol = :none, solvent::Solvent = WATER, epsilon::Real = model === :smd ? solvent.epsilon : 78.39,
    cavity::CavityOptions = CavityOptions(), solvent_radius::Real = 0.4 * ANGSTROM_TO_BOHR
) = SolvationOptions(model, epsilon, cavity, solvent, solvent_radius)

"""
    WithSolvation(method::AbstractMethod, options::SolvationOptions)

`method` in the continuum solvent of `options`. In every iteration its builder solves for the surface
charges in the potential of the nuclei, the external point charges and the total density, adds
[`solvation_fock!`](@ref QuantumEngine.Solvation.solvation_fock!)'s matrix to the Fock matrix of every
spin channel and reports the energy `solvation = ½ q·V`, plus, for the SMD model, the energy of its surface term, which depends on
the positions of the atoms alone. With `model = :none` a run is `==` to that of
`method`. Throws an `ArgumentError` for a `method` that is in a solvent already.
"""
struct WithSolvation{M <: AbstractMethod} <: AbstractMethod
    method::M
    options::SolvationOptions
    function WithSolvation(method::AbstractMethod, options::SolvationOptions)
        _is_solvated(method) && throw(ArgumentError("scf: WithSolvation needs a method that is not in a solvent already"))
        return new{typeof(method)}(method, options)
    end
end

_with_path(f::F, m::WithSolvation) where {F} = WithSolvation(_with_path(f, m.method), m.options)

_is_solvated(::AbstractMethod) = false
_is_solvated(m::Union{WithField, WithHubbard}) = _is_solvated(m.method)
_is_solvated(::WithSolvation) = true

"""
    SolvationBuilder{T,B} <: AbstractFockBuilder{T}

The builder of a [`WithSolvation`](@ref) method: the builder `inner` of the wrapped method, the basis
set `bs`, the molecule `mol`, the continuum `pcm` and the workspace `ws` of its potential integrals, each a
vector of one element, or of none for `model = :none`, the surface term `surface` of the SMD model, one or none, and the scratch `P` of the total density and `G` of the
solvent's matrix, with, for the response to a stack of densities, `stack` of the densities summed over the spins and
`charges`, a column of one number per surface point for each. [`fock_builder`](@ref) makes one; `close` closes `inner` and `ws`.
"""
struct SolvationBuilder{T <: AbstractFloat, B <: AbstractFockBuilder{T}} <: AbstractFockBuilder{T}
    inner::B
    bs::BasisSet{T}
    mol::Molecule{Float64, Vector{Atom{Float64}}}
    pcm::Vector{CPCM{T}}
    ws::Vector{PotentialWorkspace{T}}
    surface::Vector{SMDSurface}
    P::Matrix{T}
    G::Matrix{T}
    stack::Array{T, 3}
    charges::Matrix{T}
    SolvationBuilder{T, B}(inner, bs, mol, pcm, ws, surface, P, G, stack, charges) where {T, B} = new{T, B}(inner, bs, mol, pcm, ws, surface, P, G, stack, charges)
end

# The surface term of the SMD model of `o` around `mol`, none for another model.
_surface_term(o::SolvationOptions, mol::Molecule) =
    o.model === :smd ? SMDSurface[smd_surface_term(mol, o.solvent; o.solvent_radius)] : SMDSurface[]

# The continuum of `m` around `mol` and its workspace, and the workers left to the inner builder: all of
# them when the integrals are in core, else the two share `nworkers − 1` threads, as the pools of a
# density-fitting builder do.
function _continuum(m::WithSolvation, bs::BasisSet{T}, mol::Molecule, nworkers::Int, memory_limit_bytes::Int) where {T}
    m.options.model === :none && return CPCM{T}[], PotentialWorkspace{T}[], nworkers
    pcm = CPCM(build_cavity(mol, m.options.cavity, T), m.options.epsilon; nworkers)
    npacked = bs.nao * (bs.nao + 1) ÷ 2
    in_core = npacked * length(pcm.q) * sizeof(T) <= memory_limit_bytes
    w = in_core ? nworkers : cld(nworkers + 1, 2)
    ws = solvation_workspace(pcm, bs; nworkers = w, memory_limit_bytes)
    return [pcm], [ws], in_core ? nworkers : nworkers + 1 - w
end

# The builder of the gradient of a converged run of `m`: the continuum around the given inner builder. Nothing
# is computed in advance; a Fock build computes the integrals as it goes. Closes `inner` when it throws.
function _with_continuum(m::WithSolvation, inner::AbstractFockBuilder{T}, bs::BasisSet{T}, mol::Molecule) where {T}
    m.options.model === :none && return _solvation_builder(inner, bs, mol, SMDSurface[], CPCM{T}[], PotentialWorkspace{T}[])
    try
        pcm = CPCM(build_cavity(mol, m.options.cavity, T), m.options.epsilon)
        return _solvation_builder(inner, bs, mol, _surface_term(m.options, mol), [pcm], [solvation_workspace(pcm, bs; memory_limit_bytes = 0)])
    catch err
        _close_after(inner, err)
        rethrow()
    end
end

function _solvation_builder(inner::B, bs::BasisSet{T}, mol::Molecule, surface::Vector{SMDSurface}, pcm, ws) where {T, B}
    n = isempty(pcm) ? 0 : bs.nao
    return SolvationBuilder{T, B}(inner, bs, _molecule64(mol), pcm, ws, surface, zeros(T, n, n), zeros(T, n, n), zeros(T, n, n, 1), zeros(T, isempty(pcm) ? 0 : length(pcm[1].q), 1))
end

"""
    fock_builder(m::WithSolvation, ref, bs::BasisSet{T}, mol, S, H; nworkers, memory_limit_bytes, kw...) -> SolvationBuilder{T}

The continuum around `mol`, its potential integrals, and the builder of `m.method`, wrapped. The
integrals are kept when they fit `memory_limit_bytes`; they are then computed before the inner builder
opens a pool, and both use `nworkers` threads. Above the limit they are computed in every iteration, and
the workers are split between them and the inner builder. Throws the errors of
[`build_cavity`](@ref QuantumEngine.Solvation.build_cavity) and [`CPCM`](@ref QuantumEngine.Solvation.CPCM).
"""
function fock_builder(
        m::WithSolvation, ref::AbstractReference, bs::BasisSet{T}, mol::Molecule, S::AbstractMatrix, H::AbstractMatrix;
        nworkers::Int, memory_limit_bytes::Int, kw...
    ) where {T <: AbstractFloat}
    surface = _surface_term(m.options, mol)
    pcm, ws, w = _continuum(m, bs, mol, nworkers, memory_limit_bytes)
    inner = try
        fock_builder(m.method, ref, bs, mol, S, H; nworkers = w, memory_limit_bytes, kw...)
    catch err
        isempty(ws) || _close_after(ws[1], err)
        rethrow()
    end
    return _solvation_builder(inner, bs, mol, surface, pcm, ws)
end

_check_builder(m::WithSolvation, bs::BasisSet, nworkers::Int, memory_limit_bytes::Int, max_occupied::Int) =
    _check_builder(m.method, bs, nworkers, memory_limit_bytes, max_occupied)

function _state_builder(
        m::WithSolvation, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    surface = _surface_term(m.options, mol)
    pcm, ws, w = _continuum(m, bs, mol, o.nworkers, o.memory_limit_bytes)
    inner = try
        _state_builder(m.method, ref, bs, mol, S, H, _with_resources(o, w, o.memory_limit_bytes), maxocc, boys, boys_eri, logger)
    catch err
        isempty(ws) || _close_after(ws[1], err)
        rethrow()
    end
    return _solvation_builder(inner, bs, mol, surface, pcm, ws)
end

# The builder `b` of a closed run for the response to up to `nmax` densities, and the workers its point integrals take of
# `nworkers`, 1 (the calling one) when they are kept. Else one pass over them takes as many densities as fit
# `memory_limit_bytes`, on a pool that holds threads until `_close_continuum`.
function _response_continuum(b::SolvationBuilder{T, B}, nmax::Int, nworkers::Int, memory_limit_bytes::Int) where {T, B}
    (isempty(b.ws) || b.ws[1].in_core) && return b, 1
    nao, n = b.bs.nao, length(b.pcm[1].q)
    w = cld(nworkers + 1, 2)
    lmax = maximum(s -> s.l, b.bs.shells; init = 0)
    nblock = _continuum_block(T, nao, n, lmax, w, nmax, memory_limit_bytes)
    stack, charges = zeros(T, nao, nao, nblock), zeros(T, n, nblock)
    ws = solvation_workspace(b.pcm[1], b.bs; nworkers = w, memory_limit_bytes = 0, nblock)
    return SolvationBuilder{T, B}(b.inner, b.bs, b.mol, b.pcm, [ws], b.surface, b.P, b.G, stack, charges), w
end
_response_continuum(b::AbstractFockBuilder, ::Int, ::Int, ::Int) = b, 1

_close_continuum(b::SolvationBuilder) = foreach(close, b.ws)
_close_continuum(::AbstractFockBuilder) = nothing

# The densities of one pass: each takes a matrix, its packed form twice, three vectors of the points and, for each of the
# `w` workers, two of the Hermite functions of order up to `L = 2lmax + 1`.
function _continuum_block(::Type{T}, nao::Int, n::Int, lmax::Int, w::Int, nmax::Int, memory_limit_bytes::Int) where {T}
    L = 2lmax + 1
    per = nao^2 + nao * (nao + 1) + 3n + w * ((L + 1) * (L + 2) * (L + 3) ÷ 3)
    return clamp(memory_limit_bytes ÷ (sizeof(T) * per), 1, max(nmax, 1))
end

# The solvent's terms of the second derivatives of the energy at the total density `P`: none for a builder without a
# solvent. They keep `nworkers − 1` threads until they are closed.
_solvation_derivatives(b::SolvationBuilder{T}, P::Matrix{T}, nworkers::Int) where {T} =
    [SolvationDerivatives(pcm, b.bs, P, b.mol, ws; nworkers) for (pcm, ws) in zip(b.pcm, b.ws)]
_solvation_derivatives(::AbstractFockBuilder{T}, ::Matrix{T}, ::Int) where {T} = SolvationDerivatives{T}[]

# Adds the second derivatives of the surface term of a solvent.
function _add_surface_hessian!(H::Matrix, b::SolvationBuilder)
    for t in b.surface
        smd_surface_hessian!(H, t)
    end
    return H
end
_add_surface_hessian!(H::Matrix, ::AbstractFockBuilder) = H

_densities(b::SolvationBuilder) = _densities(b.inner)

function Base.close(b::SolvationBuilder)
    try
        close(b.inner)
    finally
        isempty(b.ws) || close(b.ws[1])
    end
    return nothing
end

function park!(b::SolvationBuilder)
    park!(b.inner)
    isempty(b.ws) || park!(b.ws[1])
    return nothing
end

function unpark!(b::SolvationBuilder)
    unpark!(b.inner)
    isempty(b.ws) || unpark!(b.ws[1])
    return nothing
end

exact_exchange(b::SolvationBuilder) = exact_exchange(b.inner)

# `A += B` of two matrices with the same axes.
function _accumulate!(A::Matrix, B::Matrix)
    for i in eachindex(A, B)
        A[i] += B[i]
    end
    return nothing
end

on_iteration!(b::SolvationBuilder, F, S, iter::Int) = on_iteration!(b.inner, F, S, iter)

"""
    fock!(F, b::SolvationBuilder{T}, P, C, occ) -> EnergyComponents{T}

`fock!` of the inner builder, then the solvent's matrix of the total density `Σ_σ P_σ`, on the densities
as the inner builder converted them to `T`, added to every `F_σ`. The `solvation` term is the inner
builder's plus `½ q·V` and the energy of the surface term; the other terms are the inner builder's. Throws the errors of the inner
`fock!`, an `ArgumentError` when an `F` shares memory with the builder's scratch, and a
`DimensionMismatch` when an `F` does not have the axes `1:nao × 1:nao`; nothing is written to `F` when
it throws. Allocates nothing.
"""
function fock!(
        F::NTuple{N, AbstractMatrix}, b::SolvationBuilder{T}, P::NTuple{N, AbstractMatrix}, C::NTuple{N, AbstractMatrix},
        occ::NTuple{N, AbstractVector},
    ) where {N, T}
    isempty(b.pcm) && return fock!(F, b.inner, P, C, occ)
    pcm, ws = b.pcm[1], b.ws[1]
    G, Pt = b.G, b.P
    for σ in 1:N
        (Base.mightalias(F[σ], G) || Base.mightalias(F[σ], Pt)) &&
            throw(ArgumentError("scf: fock! needs F that shares no memory with the builder's scratch"))
        axes(F[σ]) == axes(G) ||
            throw(DimensionMismatch(@msg("scf: fock! needs F of axes $(_axes_text(G)), got $(_axes_text(F[σ]))")))
    end
    c = fock!(F, b.inner, P, C, occ)
    Pin = _densities(b)
    fill!(Pt, zero(T))
    _accumulate!(Pt, Pin[1])
    for σ in 2:N
        _accumulate!(Pt, Pin[σ])
    end
    fill!(G, zero(T))
    solvation = c.solvation + solvation_fock!(G, pcm, b.bs, Pt, b.mol, ws)
    for t in b.surface
        solvation += T(t.energy)
    end
    for σ in 1:N
        Fσ = F[σ]
        for (x, i) in zip(G, eachindex(Fσ))
            Fσ[i] += x
        end
    end
    return EnergyComponents{T}(
        c.one_electron, c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, solvation, c.field, c.entropy, c.nuclear,
    )
end
