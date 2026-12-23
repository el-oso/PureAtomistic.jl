# The nuclear gradient of a converged SCF: the sum of the nuclear-repulsion, one-electron, Pulay,
# two-electron and, for a Kohn-Sham run, exchange-correlation terms.

# The continuum of a solvated run, the workspace of its potential integrals, which are not kept (the
# gradient uses each once), and the surface term of the SMD model, one or none.
struct _SolventGradient{T <: AbstractFloat}
    pcm::CPCM{T}
    bs::BasisSet{T}
    ws::PotentialWorkspace{T}
    surface::Vector{SMDSurface}
end

"""
    GradientWorkspace(mol, bs, builder; nworkers = 1, memory_limit_bytes = 512_000_000, pt2_elsewhere = false)

The workspace of [`gradient!`](@ref) for the converged SCF of the Fock builder `builder` (an
`HFBuilder`, an `RIBuilder`, a `KSBuilder`, or a `SolvationBuilder` around one of them) of the molecule `mol` in the basis set `bs`: the
one-electron workspace, the two-electron workspace of the J/K path of `builder` (an `RIBuilder` takes
`memory_limit_bytes`), the exchange fraction of the builder, the buffers of the energy-weighted
density and, for a Kohn–Sham builder with a functional, an
[`XCGradientWorkspace`](@ref QuantumEngine.DFT.XCGradientWorkspace) on the grid and functional of the
builder (for the builder of a `KohnShamWord`, one for the selected word inside a tuple of slots), so the gradient differentiates the energy of the SCF's own grid. `close` closes the
workspaces. The terms run one after the other, and their worker pools together hold `nworkers - 1` threads: with a functional
the exchange-correlation term has `cld(nworkers + 1, 2)` workers and the rest go to one other term, without one that term has them
all. The other term is the solvation term in a solvent, else the larger two-electron part (at most 24 workers): the exact contraction
of `PackedJK`, `DirectJK`, `RIK`, and `RIJ` with exact exchange, the three-center derivative of the others. Every other term runs on the
thread that calls. The workspace reads
the fields of `builder` but not its workers: a state's builder, even parked, keeps its threads until
`close`, so close the state before opening a workspace of several workers (the fields stay readable).

Throws a `NotImplemented` for a Kohn–Sham builder whose functional has a PT2 term (a double hybrid), unless `pt2_elsewhere = true`: the caller
then adds the gradient of that term, which `mp2_gradient!` of `QuantumEngine.Correlation` does, and an `ArgumentError` for a builder of any other type: the other method decorators (fields, Hubbard
terms and the like) change the energy in ways the terms of this gradient do not differentiate, and
the gradient refuses them rather than return the gradient of a different energy.
"""
struct GradientWorkspace{T <: AbstractFloat, O, W, M <: Molecule, K}
    mol::M
    one::O
    two::W
    xc::K
    a_x::T
    G::Matrix{T}
    P::Matrix{T}
    Wd::Matrix{T}
    Wb::Matrix{T}
    X::Matrix{T}
    solvent::Vector{_SolventGradient{T}}      # one element for a run in a solvent, else none
end

GradientWorkspace(
    mol::Molecule, bs::BasisSet{T}, builder::Union{HFBuilder{T}, RIBuilder{T}, KSBuilder{T}}; nworkers::Integer = 1,
    memory_limit_bytes::Integer = 512_000_000, pt2_elsewhere::Bool = false
) where {T <: AbstractFloat} = _gradient_workspace(mol, bs, builder, CPCM{T}[], SMDSurface[], nworkers, memory_limit_bytes, pt2_elsewhere)

GradientWorkspace(
    mol::Molecule, bs::BasisSet{T}, builder::SolvationBuilder{T, B}; nworkers::Integer = 1, memory_limit_bytes::Integer = 512_000_000
) where {T <: AbstractFloat, B <: Union{HFBuilder{T}, RIBuilder{T}, KSBuilder{T}}} =
    _gradient_workspace(mol, bs, builder.inner, builder.pcm, builder.surface, nworkers, memory_limit_bytes, false)

function _gradient_workspace(
        mol::Molecule, bs::BasisSet{T}, builder, pcm::Vector{CPCM{T}}, surface::Vector{SMDSurface}, nworkers::Integer, memory_limit_bytes::Integer,
        pt2_elsewhere::Bool
    ) where {T <: AbstractFloat}
    nat = length(mol.atoms)
    top = maximum(sh -> sh.atom, bs.shells; init = 0)
    top <= nat || throw(DimensionMismatch(@msg("gradients: the basis set has functions on atom $(top), above the $(nat) atoms of the molecule")))
    nworkers >= 1 || throw(ArgumentError(@msg("gradients: nworkers must be at least 1, got $nworkers")))
    # The arguments and the functional are checked before the first worker pool starts. After that a workspace only fails to
    # open for want of free threads, and the pools opened before it end when they are garbage collected.
    pt2_elsewhere || _refuse_pt2(builder)
    a_x = T(exact_exchange(builder))
    w_xc, w_rest = _split_workers(builder, Int(nworkers))
    two = _two_electron_workspace(builder, bs, a_x, isempty(pcm) ? w_rest : 1, memory_limit_bytes)
    xc = _xc_workspace(builder, bs, mol, w_xc)
    solvent = _SolventGradient{T}[_SolventGradient{T}(c, bs, PotentialWorkspace(bs, length(c.q); nworkers = w_rest, memory_limit_bytes = 0), surface) for c in pcm]
    one = OneElectronGradientWorkspace(bs)
    n = bs.nao
    return GradientWorkspace{T, typeof(one), typeof(two), typeof(mol), typeof(xc)}(
        mol, one, two, xc, a_x, zeros(T, nat, 3), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, 2n), solvent,
    )
end

# A functional with a PT2 term (a double hybrid) has an energy whose second-order term this gradient does
# not differentiate; returning the gradient of its SCF part alone would be the gradient of a different energy.
_refuse_pt2(::Union{HFBuilder, RIBuilder}) = nothing
_refuse_pt2(b::KSBuilder) = _refuse_pt2(b.xc)
_refuse_pt2(::Nothing) = nothing
# The functional is read from the workspace's concretely typed job.
_refuse_pt2(t::XCTerm) = _refuse_pt2(t.ws.job.f, t.ws.name)
_refuse_pt2(f, name::Symbol) = _refuse_pt2(pt2_fractions(f), name)
# The selected word of a Kohn–Sham word term.
_refuse_pt2(t::XCSumTerm) = _refuse_pt2(SCF._word_pt2(KOHN_SHAM_WORDS, t.which, 1), SCF._word_name(KOHN_SHAM_WORDS, t.which, 1))
function _refuse_pt2(c::Tuple, name::Symbol)
    (iszero(c[1]) && iszero(c[2])) || throw(
        NotImplemented(
            "10 §10b double-hybrid gradient",
            @msg("gradients: the functional $name has a PT2 term, which this gradient does not hold; Gradients.mp2_energy_gradient adds it")
        )
    )
    return nothing
end

_two_electron_workspace(b::HFBuilder, bs, a_x, nworkers, memory_limit_bytes) = TwoElectronGradientWorkspace(b, bs; nworkers)
_two_electron_workspace(b::RIBuilder, bs, a_x, nworkers, memory_limit_bytes) = TwoElectronGradientWorkspace(b, bs; a_x, nworkers, memory_limit_bytes)
_two_electron_workspace(b::KSBuilder, bs, a_x, nworkers, memory_limit_bytes) = _two_electron_workspace(b.hf, bs, a_x, nworkers, memory_limit_bytes)

# The worker counts of the exchange-correlation term and of the one other term that has workers. With a functional the two
# pools keep `nworkers - 1` threads together (the split of the Kohn-Sham builder's own pools), so both
# fit in the threads a run of `nworkers` has; without one the other term takes them all.
_split_workers(::Union{HFBuilder, RIBuilder}, n::Int) = (n, n)
_split_workers(b::KSBuilder, n::Int) = _split_workers(b.xc, n)
_split_workers(::Nothing, n::Int) = (n, n)
_split_workers(::Union{XCTerm, XCSumTerm}, n::Int) = (cld(n + 1, 2), n + 1 - cld(n + 1, 2))

# The exchange-correlation workspace of a builder: the grid and functional of its XC term, none for a
# builder without one.
_xc_workspace(::Union{HFBuilder, RIBuilder}, bs, mol, nworkers) = nothing
_xc_workspace(b::KSBuilder, bs, mol, nworkers) = _xc_workspace(b.xc, bs, mol, nworkers)
_xc_workspace(::Nothing, bs, mol, nworkers) = nothing

# The spec handed on is rebuilt around the concretely typed functional of the workspace's job.
_xc_workspace(t::XCTerm, bs, mol, nworkers) = _xc_gradient_workspace(t.ws, bs, mol, nworkers)

function _xc_gradient_workspace(ws, bs, mol, nworkers)
    return XCGradientWorkspace(XCSpec(ws.name, ws.job.f, ws.family), ws.job.grid, bs, mol; nworkers)
end

# The exchange-correlation gradient of a Kohn–Sham word: one slot per word as in the `XCSumTerm` it
# follows, each a vector of zero elements or, for the selected word, one workspace, so the type is one
# concrete tuple and the selected slot is reached by recursion over it.
struct XCSumGradient{L <: Tuple}
    which::Int
    slots::L
end

_xc_workspace(t::XCSumTerm, bs, mol, nworkers) = XCSumGradient(t.which, _xc_gradient_slots(t.slots, bs, mol, nworkers))

_xc_gradient_slots(::Tuple{}, bs, mol, nworkers) = ()
function _xc_gradient_slots(slots::Tuple, bs, mol, nworkers)
    here = [_xc_gradient_workspace(ws, bs, mol, nworkers) for ws in first(slots)]
    return (here, _xc_gradient_slots(Base.tail(slots), bs, mol, nworkers)...)
end

# A solvated builder around another decorator is refused under the name of that decorator's builder.
GradientWorkspace(mol::Molecule, bs::BasisSet, builder::SolvationBuilder; kw...) = GradientWorkspace(mol, bs, builder.inner; kw...)

function GradientWorkspace(::Molecule, ::BasisSet, builder::AbstractFockBuilder; kw...)
    throw(ArgumentError(@msg("gradients: the gradient supports the HFBuilder, RIBuilder and KSBuilder, not a $(nameof(typeof(builder)))")))
end

function Base.close(ws::GradientWorkspace)
    close(ws.one)
    close(ws.two)
    _close_xc(ws.xc)
    foreach(s -> close(s.ws), ws.solvent)
    return nothing
end

_close_xc(::Nothing) = nothing
_close_xc(xc::XCGradientWorkspace) = close(xc)
_close_xc(xc::XCSumGradient) = _close_slots(xc.slots)
_close_slots(::Tuple{}) = nothing
function _close_slots(slots::Tuple)
    foreach(close, first(slots))
    return _close_slots(Base.tail(slots))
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

Overwrite `res` with the gradient (Ha/bohr, `3 × natom`) of the energy of the converged `scf`: its
`total` and the components `nuclear`, `one_electron`, `pulay`, `two_electron` and, for a Kohn–Sham
builder with a functional, `xc` (the basis functions and the density at fixed grid weights) and
`xc_weight` (the Becke weights, the grid following the nuclei), and, for a
run in a solvent, `solvation` (see [`solvation_gradient!`](@ref QuantumEngine.Solvation.solvation_gradient!), and [`smd_surface_gradient!`](@ref QuantumEngine.Solvation.smd_surface_gradient!) for the surface term of the SMD model); the others are zero. The one-electron
term uses the total density, the Pulay term the energy-weighted density
`Σ_σ Σ_i n_i ε_i C_i C_iᵀ` of the stored orbital energies and occupations (so a run with a level
shift or smearing is differentiated with the energies it stored), the two-electron term the J/K path
of the builder with its exchange fraction, and the exchange-correlation terms the spin densities of
the result on the grid of the builder. Every term is added to one atom and subtracted from another,
so the rows of `total` sum to zero up to rounding.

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
    fill!(res.components.correlation, zero(T))
    fill!(res.components.dispersion, zero(T))
    isnothing(ws.xc) && fill!(res.components.xc, zero(T))
    isnothing(ws.xc) && fill!(res.components.xc_weight, zero(T))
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
    _xc_terms!(res, ws.xc, ws.G, scf)
    _solvation_term!(res, ws)
    return res
end

# The solvation term at the total density.
function _solvation_term!(res, ws::GradientWorkspace{T}) where {T}
    fill!(res.components.solvation, zero(T))
    isempty(ws.solvent) && return nothing
    s = ws.solvent[1]
    fill!(ws.G, zero(T))
    solvation_gradient!(ws.G, s.pcm, s.bs, ws.P, ws.mol, s.ws)
    for t in s.surface
        smd_surface_gradient!(ws.G, t)
    end
    _store!(res.total, res.components.solvation, ws.G)
    return nothing
end

_xc_terms!(res, ::Nothing, G, scf) = nothing

# The exchange-correlation terms of the grid the SCF integrated on: the basis-function and density term
# at fixed weights, and the Becke weight term, each kept as a component and added to the total.
function _xc_terms!(res, xc::XCGradientWorkspace{T}, G::Matrix{T}, scf::SCFResult{R, 1}) where {T, R}
    fill!(G, zero(T))
    xc_gradient!(G, xc, scf.density[1])
    _store_xc!(res, xc)
    return nothing
end

function _xc_terms!(res, xc::XCGradientWorkspace{T}, G::Matrix{T}, scf::SCFResult{R, 2}) where {T, R}
    fill!(G, zero(T))
    xc_gradient!(G, xc, scf.density[1], scf.density[2])
    _store_xc!(res, xc)
    return nothing
end

# The selected slot's terms; the other slots are empty.
_xc_terms!(res, xc::XCSumGradient, G, scf) = _xc_slot_terms!(res, xc.slots, xc.which, 1, G, scf)
_xc_slot_terms!(res, ::Tuple{}, which::Int, k::Int, G, scf) = throw(ArgumentError(@msg("gradients: no exchange-correlation slot $(which)")))
function _xc_slot_terms!(res, slots::Tuple, which::Int, k::Int, G, scf)
    which == k && return _xc_terms!(res, first(slots)[1], G, scf)
    return _xc_slot_terms!(res, Base.tail(slots), which, k + 1, G, scf)
end

function _store_xc!(res, xc::XCGradientWorkspace)
    _store!(res.total, res.components.xc, xc.xc)
    _store!(res.total, res.components.xc_weight, xc.xc_weight)
    return nothing
end

"""
    gradient(mol, bs, scf, builder; dispersion = false, nworkers = 1, memory_limit_bytes = 512_000_000) -> GradientResult

The gradient of the converged `scf` of `builder` (Hartree–Fock or Kohn–Sham), on a workspace that the call opens and
closes; see [`gradient!`](@ref). `dispersion` adds the gradient of the D3(BJ) energy as the component `dispersion`: `true` with the published parameters of the
method ([`d3_parameters`](@ref QuantumEngine.Dispersion.d3_parameters), which throws for a method without any), or a [`D3BJ`](@ref QuantumEngine.Dispersion.D3BJ).
"""
function gradient(mol::Molecule, bs::BasisSet{T}, scf::SCFResult, builder; dispersion::Union{Bool, Dispersion.D3BJ} = false, kw...) where {T}
    d3 = _dispersion_choice(T, builder, dispersion)
    isempty(d3) || Dispersion.check_elements(mol)
    ws = GradientWorkspace(mol, bs, builder; kw...)
    try
        res = GradientResult{T}(length(mol.atoms))
        gradient!(res, ws, scf)
        _with_dispersion(res, d3, mol)
        return res
    finally
        close(ws)
    end
end

# The parameters a `dispersion` keyword asks for, a vector of at most one element: those of the method or builder `m`, or the ones given.
_dispersion_choice(::Type{T}, m, choice::Bool) where {T} = choice ? Dispersion.D3BJ{T}[Dispersion.d3_parameters(_dispersion_word(m), T)] : Dispersion.D3BJ{T}[]
_dispersion_choice(::Type{T}, m, d3::Dispersion.D3BJ) where {T} = Dispersion.D3BJ{T}[Dispersion.D3BJ{T}(d3.s6, d3.s8, d3.a1, d3.a2)]

# The name under which `Dispersion.d3_parameters` lists the method of a builder or of an evaluator.
_dispersion_word(::Union{HFBuilder, RIBuilder, HartreeFock, Nothing}) = :hf
_dispersion_word(b::KSBuilder) = _dispersion_word(b.xc)
_dispersion_word(b::SolvationBuilder) = _dispersion_word(b.inner)
_dispersion_word(t::XCTerm) = t.ws.name
_dispersion_word(t::XCSumTerm) = SCF._word_name(KOHN_SHAM_WORDS, t.which, 1)
_dispersion_word(m::KohnSham) = m.spec.name
_dispersion_word(::KohnSham{<:XCSpec{Nothing}}) = :hf
_dispersion_word(m::KohnShamWord) = SCF._word_name(KOHN_SHAM_WORDS, m.word, 1)
_dispersion_word(m::WithSolvation) = _dispersion_word(m.method)

# Adds the D3(BJ) gradient of `mol` to a result whose `dispersion` component is zero and returns the energy, which the energy of the SCF does not hold.
function _with_dispersion(res::GradientResult{T}, dispersion::Vector{Dispersion.D3BJ{T}}, mol::Molecule) where {T}
    E = zero(T)
    G = res.components.dispersion
    for d3 in dispersion
        E += Dispersion.dispersion_gradient!(G, Dispersion.D3Workspace{T}(mol), d3, mol)
        _accumulate!(res.total, G)
    end
    return E
end
