# The state of a self-consistent field run, its iteration `scf_step!`, the loop `resume_scf` and
# the whole run `run_scf`.

"""
    SCFState{T, R, N, B}

The buffers and progress of a self-consistent field run of reference `R` (`N = nspin(R())` spin
channels) with element type `T` and Fock builder `B`; [`SCFState`](@ref)`(ref, mol, bs, method; …)`
builds one. It holds the options, the builder, the electron counts, the overlap `S`, the core
Hamiltonian `H`, the orthogonalizer `X = S^{-1/2}` and `Shalf = S^{1/2}`, the nuclear repulsion
`Vnn`, an `EigenWorkspace`, the `DIIS` of all channels together, the [`Stabilizer`](@ref), and
per channel the input density `P` of the next iteration, the output density `Pnew`, the Fock
matrix `F` of the last input density (unmixed), the DIIS extrapolation `Fx`, the mixed Fock matrix
`Fp` (the previous mixed Fock matrix of the mixing schedule; before the first iteration `H`, or the
first Fock matrix itself in a run without the start-up iterations), the DIIS error `err`, the orbitals `C`, energies `ε` and
occupations `occ`. `history` holds one
[`IterationRecord`](@ref) per iteration of [`resume_scf`](@ref); `iter` is the number of
iterations taken, `restart` whether the run starts from a given [`DensityGuess`](@ref) near its solution
(judged in the first iteration by [`scf_step!`](@ref)), `startup` whether a run that is no restart takes the start-up
iterations of the mixing schedule, `energy_old` the energy of the last one,
`entropy` the entropy term of the occupations of `P`, `components` the energy terms of the last
iteration, and `energy_tol`,
`commutator_tol` and `density_tol` the thresholds in effect: the options' values, or with
`auto_tolerances` `FLOOR_MULTIPLE` times the floors, set after the first iteration (zero before).
`floor_inputs` holds the quantities of the first iteration the floors are computed from (its
energy, `‖F‖_F` of its Fock matrix, `‖P‖_F` and the largest |entry| of its input density), and
`floors_checked` says whether the thresholds have passed the floor check.
"""
mutable struct SCFState{T <: AbstractFloat, R <: AbstractReference, N, B <: AbstractFockBuilder{T}}
    const reference::R
    const options::SCFOptions{T}
    const builder::B
    const n_alpha::Int
    const n_beta::Int
    const nelec::NTuple{N, Int}
    const S::Matrix{T}
    const H::Matrix{T}
    const X::Matrix{T}
    const Shalf::Matrix{T}
    const Vnn::T
    const ws::EigenWorkspace{T}
    const diis::DIIS{T}
    const stabilizer::Stabilizer{T}
    const P::NTuple{N, Matrix{T}}
    const Pnew::NTuple{N, Matrix{T}}
    const F::NTuple{N, Matrix{T}}
    const Fx::NTuple{N, Matrix{T}}
    const Fp::NTuple{N, Matrix{T}}
    const err::NTuple{N, Matrix{T}}
    const FP::Matrix{T}
    const FPS::Matrix{T}
    const FR::Matrix{T}
    const R::Matrix{T}
    const SC::Matrix{T}
    const C::NTuple{N, Matrix{T}}
    const ε::NTuple{N, Vector{T}}
    const occ::NTuple{N, Vector{T}}
    const spherical::_SphericalAtom{T}
    restart::Bool
    const startup::Bool
    const history::Vector{IterationRecord{T}}
    iter::Int
    energy_old::T
    entropy::T
    components::EnergyComponents{T}
    energy_tol::T
    commutator_tol::T
    density_tol::T
    floor_inputs::NTuple{4, T}
    floors_checked::Bool
end

"""
    SCFState(ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod;
             options::SCFOptions{T} = SCFOptions{T}(), guess = DefaultGuess(), S = nothing, H = nothing,
             logger = Logger(devnull, devnull; verbosity = Silent), boys = boys!, boys_eri = boys)
        -> SCFState{T, R, N, B}

The state of a run of `method` on `mol` in the basis `bs`, ready for its first iteration. In order:

1. The options are checked against what is built: `diis = :ediis` or `:adiis` throws
   `NotImplemented("04-scf §EDIIS", …)`; a `KohnSham` method whose functional has a PT2 term (a double
   hybrid) with `RestrictedOpenReference()` throws `NotImplemented("09-post-hf §double hybrid", …)`. A restricted reference needs equal α and β electron
   counts (`System.nalpha`, `System.nbeta`); it has one channel holding all of them, an
   unrestricted reference an α channel of `n_α` and a β channel of `n_β` electrons.
   Then, before anything is computed: the sizes of a given `S` and `H` (step 2), the finiteness of
   a given `H` in `T` (`NumericalError`, the message of `fock_builder`), the spin-channel count and
   size of a `DensityGuess`, the per-atom checks of a [`SADGuess`](@ref), and the builder's checks
   that need neither `S` nor `H` (its worker count, the memory of its stores and scratch, and the
   threads of its pools; see `fock_builder`), and that `newton_below > 0` goes with an unrestricted
   or restricted open-shell reference, `HartreeFock` (in a solvent or not) and no smearing (`ArgumentError`). So a configuration that is refused throws before any
   integral is computed.
2. `S` and `H`, when given, are checked to be `nao × nao` and copied through their axes into
   `Matrix{T}`; the missing ones are computed on a `OneElectronWorkspace(bs; nworkers,
   memory_limit_bytes, boys)` with the options' worker count and memory limit: `S` by `overlap!`,
   `H` as the kinetic matrix plus the nuclear attraction (`kinetic!`, `nuclear_attraction!`, then
   `H .+= V`, as `core_hamiltonian` forms it, so `H` is `==` its result). With `nworkers > 1` the
   workspace opens a worker pool, which is closed before the state goes on, also when a call throws;
   computing `H` there needs a `Molecule{Float64, Vector{Atom{Float64}}}`, which is checked before
   the workspace opens.
3. `Vnn = T(nuclear_repulsion(mol))`; `X` and `Shalf` by `lowdin_orthogonalizer!` with
   `options.lenient`. When eigenvalues of `S` were raised to the threshold, a warning naming their
   count, the threshold and the smallest eigenvalue is logged on `logger`.
4. The guess: [`DefaultGuess`](@ref) stands for `SADGuess()` or `GWHGuess()`.
   `GWHGuess()` takes the orbitals of `gwh_guess!` in every channel; `CoreGuess()` those of `core_guess!`, with column 1 of the β orbitals multiplied by
   `options.beta_break` when `n_α ≠ n_β`; each channel then takes the occupations of `occupations!`
   (at most 2 electrons per orbital restricted, 1 unrestricted; fractional with smearing), whose
   entropy terms are summed into `entropy`, and the density of `density!`. `DensityGuess(P, C, occ)` is
   copied, with an entropy term of zero (it enters the energy of the first iteration only).
   `SADGuess` runs its atomic calculations, assembles their densities into each channel and takes
   their natural orbitals and occupations, with an entropy term of zero.
5. `DIIS{T}(nao, options.diis_subspace; channels)`, with the subspace as given and one channel
   per spin of an unrestricted reference, one otherwise (a restricted open-shell run extrapolates
   its one effective Fock matrix).
6. Every other buffer of the state.
7. Last, the builder `fock_builder(method, ref, bs, mol, S, H; nworkers, memory_limit_bytes, boys,
   boys_eri)` from the options, which may open worker pools. A builder runs its checks before it
   opens a pool and closes the pools it opened when a later one throws (`fock_builder`), and the
   state closes the builder when logging its split throws, so a throw of the constructor leaves no
   pool open. An `RIJK` or `RIK`
   builder also takes `max_occupied = nalpha(mol)`, or `bs.nao` when `options.smearing ≠ :none`; the more numerous orbitals
   of a `SADGuess` go through it in batches.
   For `RIJ` and `RIK` with a direct context (the packed three-center tensor above
   `memory_limit_bytes`) and `nworkers > 1`, the split of the workers between the context and the
   `JKWorkspace` is read from the built builder and logged at `Normal` on `logger` as
   `"scf: worker split: RI w_ri, J/K w_jk"`.

`boys` is the Boys function of the one-electron integrals and `boys_eri` that of the four-center
ones. Close the state with `close` when it is not run by [`run_scf`](@ref).

Throws the `NotImplemented` errors above; an `ArgumentError` for unequal α and β counts of a
restricted reference, a `DensityGuess` with another spin-channel count or a `SADGuess` its checks
refuse; a `DimensionMismatch` when `S` or `H` is not `nao × nao` or a `DensityGuess` is not of size `nao`; a `NumericalError`
when a given `H` has an entry that is not finite in `T`; and the errors of
`lowdin_orthogonalizer!`, the guesses and `fock_builder`. Among the latter, a `Float32` RI method
whose auxiliary metric has `eps(Float32) · cond_kept ≥ 1` throws the `ArgumentError` of
`RIContext`: density fitting in `Float32` has no error bound there (water with
`def2-universal-jkfit` is such a case; a `Float64` state works).
"""
function SCFState(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod;
        options::SCFOptions{T} = SCFOptions{T}(), guess = DefaultGuess(), S = nothing, H = nothing,
        logger::Logger = Logger(devnull, devnull; verbosity = Silent), boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    start = _start_guess(guess, ref, T)
    return _checked_state(ref, mol, bs, _by_value(T, method), options, start, S, H, logger, boys, boys_eri)
end

# On macOS, the advice to load AppleAccelerate, which has the matrix products computed by the library of the system. It is given once per
# process and at the first run, not when the package is loaded, so that AppleAccelerate can be loaded after it. Elsewhere it does not exist.
@static if Sys.isapple()
    const _advise_accelerate = Base.OncePerProcess{Nothing}() do
        if !Base.generating_output() && isnothing(Base.get_extension(parentmodule(@__MODULE__), :QuantumEngineAppleAccelerateExt))
            @info """
            QuantumEngine computes faster on a Mac with Accelerate. Add the package AppleAccelerate to your environment and load it before the calculation:
                import Pkg; Pkg.add("AppleAccelerate")
                using AppleAccelerate
            For the program `quantum_engine`, add it to the default environment of Julia, write the line
                push!(LOAD_PATH, "@v#.#"); using AppleAccelerate
            to a file, here accelerate.jl, and run `quantum_engine -L accelerate.jl -- run FILE`."""
        end
        return nothing
    end
end

# `SCFState` after the guess has become a `StartGuess`: the checks, then the state.
function _checked_state(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod, options::SCFOptions{T}, start::StartGuess,
        S, H, logger::Logger, boys::F, boys_eri::G,
    ) where {T <: AbstractFloat, F, G}
    _check_reference_options(ref, options)
    _check_reference_method(ref, method)
    _check_newton(ref, method, options)
    _check_built(options)
    na, nb = nalpha(mol), nbeta(mol)
    _check_counts(ref, na, nb)
    n = bs.nao
    _check_given(S, n, "S")
    _check_given(H, n, "H")
    isnothing(H) || _check_finite_H(T, H)
    _check_guess(start, ref, n)
    start = _resolve_default(start, ref, mol, bs)
    _check_guess_atoms(start, ref, mol)
    # A configuration the builder refuses is refused before any integral is computed.
    maxocc = _max_occupied(bs, mol, options)
    _check_builder(method, bs, options.nworkers, options.memory_limit_bytes, maxocc)
    @static Sys.isapple() && _advise_accelerate()
    return _new_state(ref, mol, bs, method, options, start, _SphericalAtom{T}(), maxocc, S, H, logger, boys, boys_eri)
end

# The orbitals, occupations and densities of the first iteration, from the guess `start`: the
# arm of its kind, each returning the entropy term.
function _start_state!(
        ref::AbstractReference, start::StartGuess{N, T}, spherical::_SphericalAtom{T}, sad::Vector{_SADStart{T}}, P, C, ε, occ,
        S, H, X, ws::EigenWorkspace{T}, nelec, o::SCFOptions{T},
    ) where {N, T}
    k = start.kind
    if k === GWH_GUESS
        return _start!(ref, P, C, ε, occ, GWHGuess(), S, H, X, ws, nelec, o)
    elseif k === CORE_GUESS
        return _start!(ref, P, C, ε, occ, CoreGuess(), S, H, X, ws, nelec, o)
    elseif k === DENSITY_GUESS
        return _start!(ref, P, C, ε, occ, start.density[1], S, H, X, ws, nelec, o)
    elseif k === SAD_GUESS
        return _start!(ref, P, C, ε, occ, sad[1], S, H, X, ws, nelec, o)
    else
        return _start!(ref, P, C, ε, occ, spherical, S, H, X, ws, nelec, o)
    end
end

# The prepared SAD start of `start`, the only element of the result, or no element for any other
# kind. The preparation runs the atoms through `_new_state`, so `_new_state` reaches itself
# statically through here; the run's recursion ends because each atomic run has the `SPHERICAL_GUESS`
# kind, which prepares nothing.
_sad_start(start::StartGuess, mol, bs::BasisSet{T}, Shalf, o, boys::F, boys_eri::G) where {T, F, G} =
    start.kind === SAD_GUESS ?
    [_prepare_sad(SADGuess(start.charges, start.spins), mol, bs, Shalf, o, boys, boys_eri)] : _SADStart{T}[]

# The state after the checks of `SCFState`, its guess `start` and its occupation rule `spherical`
# (empty: the aufbau occupations). The atomic runs of a `SADGuess` enter here with the
# `_SphericalAtom` rule.
function _new_state(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod, options::SCFOptions{T}, start::StartGuess,
        spherical::_SphericalAtom{T}, maxocc::Int, S, H, logger::Logger, boys::F, boys_eri::G,
    ) where {T <: AbstractFloat, F, G}
    na, nb = nalpha(mol), nbeta(mol)
    n = bs.nao
    Sm, Hm = _one_electron(bs, mol, S, H, boys, options)
    Vnn = T(nuclear_repulsion(mol))
    ws = EigenWorkspace{T}(n)
    X, Shalf = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n)
    lowdin_orthogonalizer!(X, Shalf, Sm, ws; lenient = options.lenient)
    ws.nfloored > 0 && _log_floored(logger, ws, n)
    nv = _channels(ref)
    mats() = ntuple(_ -> zeros(T, n, n), nv)
    vecs() = ntuple(_ -> zeros(T, n), nv)
    P, C, ε, occ = mats(), mats(), vecs(), vecs()
    nelec = _nelec(ref, na, nb)
    sad = _sad_start(start, mol, bs, Shalf, options, boys, boys_eri)
    entropy = _start_state!(ref, start, spherical, sad, P, C, ε, occ, Sm, Hm, X, ws, nelec, options)
    diis = DIIS{T}(n, options.diis_subspace; channels = _diis_channels(ref))
    Fp = ntuple(_ -> copy(Hm), nv)
    z = zero(T)
    comps = EnergyComponents{T}(z, z, z, z, z, z, z, z, z, z)
    tols = options.auto_tolerances ? (z, z, z) : (options.energy_tol, options.commutator_tol, options.density_tol)
    Pnew, Fs, Fx, err = mats(), mats(), mats(), mats()
    FP, FPS = zeros(T, n, n), zeros(T, n, n)
    nr = ref isa RestrictedOpenReference ? n : 0
    FR, R, SC = zeros(T, nr, nr), zeros(T, nr, nr), zeros(T, nr, nr)
    stab, history = Stabilizer{T}(), IterationRecord{T}[]
    # The builder may open a worker pool, so it comes after every allocation and check.
    builder = _state_builder(method, ref, bs, mol, Sm, Hm, options, maxocc, boys, boys_eri, logger)
    return _assemble_state(
        builder, ref, options, na, nb, nelec, Sm, Hm, X, Shalf, Vnn, ws, diis, stab, P, Pnew, Fs, Fx, Fp, err, FP, FPS, FR, R, SC,
        C, ε, occ, spherical, start.kind === DENSITY_GUESS, _takes_startup(ref, start.kind), history, 0, z, entropy, comps, tols[1], tols[2], tols[3], (z, z, z, z), false,
    )
end

# The state with its builder's type as a type parameter. The builder of a method with a worker pool
# is one of two types (a pool or none) that depends on `options.nworkers`, so `typeof(builder)` in
# the caller is not a single type; dispatching on the builder here makes each type its own call.
function _assemble_state(
        builder::B, ref::R, options::SCFOptions{T}, na, nb, nelec::NTuple{N, Int}, Sm, Hm, X, Shalf, Vnn, ws, diis, stab, P, Pnew, Fs, Fx,
        Fp, err, FP, FPS, FR, Rm, SC, C, ε, occ, spherical, restart, startup, history, iter, energy_old, entropy, comps, etol, ctol, dtol, floors, checked,
    ) where {T, R, N, B}
    return SCFState{T, R, N, B}(
        ref, options, builder, na, nb, nelec, Sm, Hm, X, Shalf, Vnn, ws, diis, stab, P, Pnew, Fs, Fx, Fp, err, FP, FPS, FR, Rm, SC,
        C, ε, occ, spherical, restart, startup, history, iter, energy_old, entropy, comps, etol, ctol, dtol, floors, checked,
    )
end

# The Fock builder of a state. With a fitted K it holds `maxocc` occupied orbitals per channel
# (`_max_occupied`). With one fitted and one exact matrix it logs, once built, the split of its workers.
function _state_builder(
        m::HartreeFock, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger,
    ) where {F, G}
    b = fock_builder(
        m, ref, bs, mol, S, H; nworkers = o.nworkers, memory_limit_bytes = o.memory_limit_bytes,
        max_occupied = maxocc, boys, boys_eri,
    )
    _log_worker_split(logger, b, o)
    return b
end
_state_builder(m::AbstractMethod, ref, bs::BasisSet, mol::Molecule, S, H, o::SCFOptions, maxocc::Int, boys::F, boys_eri::G, logger::Logger) where {F, G} =
    fock_builder(m, ref, bs, mol, S, H; nworkers = o.nworkers, memory_limit_bytes = o.memory_limit_bytes, max_occupied = maxocc, boys, boys_eri)

# The occupied orbitals an RI-K builder holds per channel: `nalpha(mol)`, or every orbital (`nao`) when smearing occupies more
# than the electron count. A guess that occupies more does not count: its one Fock build takes them in batches.
_max_occupied(bs::BasisSet, mol::Molecule, o::SCFOptions) = o.smearing === :none ? nalpha(mol) : bs.nao

# The split of the workers of a built RIJ or RIK builder with a direct context, read from its pools
# and logged at `Normal`. When the log throws, the builder is closed before the error propagates.
function _log_worker_split(logger::Logger, b::HFBuilder, o::SCFOptions)
    (o.nworkers > 1 && !isempty(b.half) && !b.ctx[1].in_core) || return nothing
    try
        log_print(logger, Normal, @msg("scf: worker split: RI $(b.ctx[1].nworkers), J/K $(b.half[1].nworkers)"))
    catch err
        _close_after(b, err)
        rethrow()
    end
    return nothing
end

# The spin channels of a reference and the electron count of each.
_channels(::RestrictedReference) = Val(1)
_channels(::UnrestrictedReference) = Val(2)
_channels(::RestrictedOpenReference) = Val(2)
_nelec(::RestrictedReference, na::Int, nb::Int) = (na + nb,)
_nelec(::UnrestrictedReference, na::Int, nb::Int) = (na, nb)
_nelec(::RestrictedOpenReference, na::Int, nb::Int) = (na, nb)

# The electrons of an orbital: 2 in the one channel of a restricted reference, 1 in each channel of
# an unrestricted one.
_orbital_electrons(N::Int) = N == 1 ? 2 : 1

# The first DIIS extrapolation iteration of a reference.
_diis_start(o::SCFOptions, ::RestrictedReference) = o.diis_start[1]
_diis_start(o::SCFOptions, ::UnrestrictedReference) = o.diis_start[2]
_diis_start(o::SCFOptions, ::RestrictedOpenReference) = o.diis_start[2]

# The Fock matrices DIIS extrapolates together: both spins of an unrestricted run, and the one
# effective Fock matrix of a restricted open-shell run.
_diis_channels(::AbstractReference) = 1
_diis_channels(::UnrestrictedReference) = 2

function _check_counts(::RestrictedReference, na::Int, nb::Int)
    na == nb || throw(ArgumentError(@msg("scf: a restricted reference needs equal α and β electron counts, got $(na) and $(nb)")))
    return nothing
end
_check_counts(::UnrestrictedReference, na::Int, nb::Int) = nothing
_check_counts(::RestrictedOpenReference, na::Int, nb::Int) = nothing

# A restricted open-shell run has no fractional occupations: they break the closed, open and
# virtual partition of its orbitals.
_check_reference_options(::AbstractReference, o::SCFOptions) = nothing
function _check_reference_options(::RestrictedOpenReference, o::SCFOptions)
    o.smearing === :none ||
        throw(ArgumentError(@msg("scf: smearing = :$(o.smearing) with a RestrictedOpenReference is not defined: fractional occupations break its closed, open and virtual partition")))
    return nothing
end

# The PT2 term of a double hybrid is a closed-shell or unrestricted one; the restricted open-shell
# determinant has no definition of it here.
_check_reference_method(::AbstractReference, ::AbstractMethod) = nothing
_check_reference_method(ref::RestrictedOpenReference, m::Union{WithField, WithHubbard, WithSolvation, OnDevice}) = _check_reference_method(ref, m.method)
function _check_reference_method(::RestrictedOpenReference, m::KohnSham)
    pt2(m.spec) == (0, 0) ||
        throw(NotImplemented("09-post-hf §double hybrid", @msg("the functional $(m.spec.name) has a PT2 term, which a RestrictedOpenReference does not define")))
    return nothing
end

function _check_reference_method(::RestrictedOpenReference, m::KohnShamWord)
    c = _word_pt2(KOHN_SHAM_WORDS, m.word, 1)
    (iszero(c[1]) && iszero(c[2])) ||
        throw(NotImplemented("09-post-hf §double hybrid", @msg("the functional $(_word_name(KOHN_SHAM_WORDS, m.word, 1)) has a PT2 term, which a RestrictedOpenReference does not define")))
    return nothing
end

# Options that later parts of the module build.
function _check_built(o::SCFOptions)
    o.diis in (:ediis, :adiis) &&
        throw(NotImplemented("04-scf §EDIIS", @msg("diis = :$(o.diis) is not built; use :cdiis or :none")))
    return nothing
end

# The spin-channel count and size of a `DensityGuess` against the reference and the basis.
function _check_guess(g::DensityGuess{M}, ref::AbstractReference, n::Int) where {M}
    N = nspin(ref)
    M == N || throw(ArgumentError(@msg("scf: a DensityGuess of $(M) spin channels for a reference of $(N)")))
    size(g.P[1], 1) == n ||
        throw(DimensionMismatch(@msg("scf: a DensityGuess of size $(size(g.P[1], 1)) for a basis of $(n) functions")))
    return nothing
end
function _check_guess(g::DensityGuess{2}, ::RestrictedOpenReference, n::Int)
    size(g.P[1], 1) == n ||
        throw(DimensionMismatch(@msg("scf: a DensityGuess of size $(size(g.P[1], 1)) for a basis of $(n) functions")))
    g.C[1] == g.C[2] ||
        throw(ArgumentError(@msg("scf: a restricted open-shell DensityGuess needs one orbital set, the two spin channels hold different C")))
    all(i -> g.occ[2][i] <= g.occ[1][i], eachindex(g.occ[1], g.occ[2])) ||
        throw(ArgumentError(@msg("scf: a restricted open-shell DensityGuess needs the beta occupations inside the alpha occupations")))
    return nothing
end

_check_given(::Nothing, n::Int, name::String) = nothing
function _check_given(A::AbstractMatrix, n::Int, name::String)
    size(A) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: SCFState needs $(name) of size $(n) × $(n), got $(size(A, 1)) × $(size(A, 2))")))
    return nothing
end

# S and H as `Matrix{T}`: the given ones copied through their axes, the others computed on a
# workspace with the options' workers, closed before it returns.
function _one_electron(bs::BasisSet{T}, mol::Molecule, S, H, boys::F, o::SCFOptions) where {T, F}
    n = bs.nao
    Sm, Hm = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n)
    if isnothing(S) || isnothing(H)
        (o.nworkers > 1 && isnothing(H)) && _threaded_molecule(mol)
        ows = OneElectronWorkspace(bs; nworkers = o.nworkers, memory_limit_bytes = o.memory_limit_bytes, boys)
        try
            isnothing(S) && overlap!(Sm, bs, ows)
            if isnothing(H)
                V = Matrix{T}(undef, n, n)
                kinetic!(Hm, bs, ows)
                nuclear_attraction!(V, bs, mol, ows)
                Hm .+= V
            end
        finally
            close(ows)
        end
    end
    _copy_given!(Sm, S)
    _copy_given!(Hm, H)
    return Sm, Hm
end

_copy_given!(::Matrix, ::Nothing) = nothing
function _copy_given!(M::Matrix{T}, A::AbstractMatrix) where {T}
    for (k, x) in zip(eachindex(M), A)
        M[k] = T(x)
    end
    return nothing
end

function _log_floored(logger::Logger, ws::EigenWorkspace{T}, n::Int) where {T}
    λ = ws.λ
    t = overlap_tol(T, n, λ[n])
    log_warning(
        logger,
        @msg("scf: the overlap matrix has $(ws.nfloored) eigenvalues below $(Float64(t)) (λ_min = $(Float64(λ[1]))); they were raised to $(Float64(t)) (lenient)"),
    )
    return nothing
end

# The guess orbitals, occupations and density into the state's buffers; returns the entropy term.
function _guess!(P, C, ε, occ, ::GWHGuess, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    for σ in eachindex(C)
        gwh_guess!(C[σ], ε[σ], H, S, X, ws)
    end
    return _occupy!(P, C, ε, occ, ws, nelec, o)
end

function _guess!(P, C, ε, occ, ::CoreGuess, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    for σ in eachindex(C)
        # Only the β channel (σ = 2) of unequal α and β counts takes `beta_break`.
        b = (σ == 2 && nelec[1] != nelec[2]) ? o.beta_break : one(T)
        core_guess!(C[σ], ε[σ], H, X, ws; beta_break = b)
    end
    return _occupy!(P, C, ε, occ, ws, nelec, o)
end

function _guess!(P, C, ε, occ, g::DensityGuess{M}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {M, T}
    for s in 1:M
        copyto!(P[s], g.P[s])
        copyto!(C[s], g.C[s])
        copyto!(occ[s], g.occ[s])
    end
    return zero(T)
end

# The occupations of channel σ of a state into `occ`, from its orbitals `C` and energies `ε`, and
# their entropy term: those of `occupations!`, or of the state's spherically averaged atomic rule.
function _occupy_channel!(occ::Vector{T}, ε::Vector{T}, C::Matrix{T}, st::SCFState{T}, σ::Int, g::Int) where {T}
    isempty(st.spherical.counts) || return _spherical_occupations!(occ, C, st.S, st.spherical)
    return occupations!(occ, ε, st.nelec[σ], g, st.options, st.ws)
end

function _occupy!(P, C, ε, occ, ws::EigenWorkspace{T}, nelec, o) where {T}
    g = _orbital_electrons(length(P))
    entropy = zero(T)
    for σ in eachindex(P)
        entropy += occupations!(occ[σ], ε[σ], nelec[σ], g, o, ws)
        density!(P[σ], C[σ], occ[σ], ws)
    end
    return entropy
end

# The start-up iterations of the mixing schedule: `mix!` and the density mixing treat the 0-based
# iterations 0 to 2 apart from the later ones, and DIIS starts at `diis_start`.
const STARTUP_ITERATIONS = 3

# A run from a given density is a restart when the commutator norm of its first iteration is below this
# value. One step of 0.5 to 2 fs away the norm is 1e-3 to 0.8 (water and OH in STO-3G); water in 6-31G
# stretched to twice its bond lengths gives 1.0 to 5.7 and takes the start-up schedule of a cold start.
# No smaller value keeps out the restarts from a distant geometry that end in a higher state: for H3 their
# norms are 0.016 to 0.082, and those of the harmless restarts within 0.6 bohr reach 0.16.
const RESTART_MAX_ERROR = 1.0

# Judges `st.restart` in the first iteration, whose commutator norm is `err`.
function _judge_restart!(st::SCFState{T}, err::T) where {T}
    st.iter == 0 && (st.restart &= err < T(RESTART_MAX_ERROR))
    return nothing
end

# The position of the 0-based iteration `st.iter` in that schedule. The schedule leads a rough guess
# towards the solution by mixing in the core Hamiltonian and earlier matrices; a restart is close to its
# solution and would lose it, so it starts after the start-up iterations.
_schedule_position(st::SCFState) = _skips_startup(st) ? st.iter + STARTUP_ITERATIONS : st.iter
_skips_startup(st::SCFState) = st.restart || !st.startup

# Whether a run from a guess of kind `k` takes the start-up iterations. A restricted run from superposed atomic densities
# leaves them out: the mean `½F + ½H` of iteration 0 has half of the electron repulsion and moves whole electrons between
# the atoms of a large molecule. The other guesses keep them: from the GWH guess more small molecules fail without them
# (docs/src/scf.md, "The default guess").
_takes_startup(::AbstractReference, ::GuessKind) = true
_takes_startup(::RestrictedReference, k::GuessKind) = k !== SAD_GUESS

# When the plain iteration shrinks the error by a factor ρ per step, the DIIS solution of two pairs has
# `Σ|c_i| = (1 + ρ)/(1 − ρ)`, above the limit of 4 for ρ > 0.6: a slowly converging run then never
# extrapolates. Large coefficients are safe once the error is small, where the iteration is linear, but
# they also hold a cold start at a saddle point that the slow iteration leaves. So the limit is raised
# only while the newest error norm is below `DIIS_NEAR_ERROR`, in a restart from its first iteration and
# in a cold start from the 0-based iteration `DIIS_RELEASE_ITERATION`. 24 is the lowest value at which no
# case of the measured set that converges under the limit 4 ends in another state (at 23 one does); a larger
# value only delays the slow runs, of which NO/6-31G already needs about the default 50 iterations. See
# docs/src/scf.md, "DIIS near convergence", before changing it.
const DIIS_NEAR_ERROR = 1.0e-2
const DIIS_RELEASE_ITERATION = 24
const DIIS_NEAR_COEFFICIENT_SUM = 1.0e3

function _max_coefficient_sum(st::SCFState{T}) where {T}
    near = _newest_error_norm(st.diis) < T(DIIS_NEAR_ERROR)
    return T(near && (st.restart || st.iter >= DIIS_RELEASE_ITERATION) ? DIIS_NEAR_COEFFICIENT_SUM : DIIS_MAX_COEFFICIENT_SUM)
end

"""
    scf_step!(st::SCFState{T, R, N}) -> IterationRecord{T}

One iteration of a run with `iter = st.iter` (0-based), on the `N` spin channels of the reference:
the total density of a restricted run (`N = 1`, 2 electrons per orbital), or the α and β densities
of an unrestricted one (`N = 2`, 1 electron per orbital).

1. `F_σ = fock!` of the input densities `P_σ`; the energy terms are those of the builder with
   `one_electron = Σ_σ tr(P_σ, H)` (the lower-triangle trace of the builder), `entropy = st.entropy`
   and `nuclear = Vnn`, and the energy is their [`total`](@ref); `ΔE` is the change from the last
   iteration (zero at iteration 0). The [`Stabilizer`](@ref) counts the sign flips of ΔE, after
   which the iteration oscillates when `sign_flips ≥ 8` and `|ΔE| > 0.1`; then, with
   `auto_stabilize`, [`stabilize!`](@ref) runs on the energy with the state's DIIS.
2. The DIIS error of each channel, `F_σ P_σ S − S P_σ F_σ`, formed as `A − Aᵀ` with
   `A = (F_σ P_σ) S`.
3. With `diis = :cdiis` the Fock matrices and errors of all channels are pushed onto the state's
   DIIS as one pair, and from iteration `diis_start[1]` (restricted) or `diis_start[2]`
   (unrestricted) on `extrapolate!` is tried, giving every channel the same coefficients.
   Its limit on `Σ|c_i|` is 4, raised to 1000 while the newest error norm is below 1e-2 in a restart,
   and in any run from iteration 24 on.

A restart (`st.restart`: a run from a given `DensityGuess` whose first commutator norm is below 1) takes the start rule of step 3 and the
mixing rules of steps 4 and 5 as they are at iteration `iter + 3`, after the start-up: its input
density is close to the solution, and mixing in `H` would lose it. A restricted run from a [`SADGuess`](@ref) takes the same rules,
without the raised limit of step 3 before iteration 24.

Then for each channel σ in turn:

4. The channel's mixed Fock matrix in `Fp_σ`: with the damping `d` positive, [`mix!`](@ref) with
   `d` (`options.damping` until the stabilizer has added damping, then
   `min(options.damping + stab.damping, 0.9)`); otherwise, for a restricted run, `mix!` by the
   oracle's RHF schedule, and for an unrestricted run `F_σ` (or its DIIS extrapolation) as it is,
   the oracle's UHF rule. From iteration 1 on, when the level shift
   `options.level_shift + s_osc + stab.shift` (`s_osc = 0.2` when the iteration oscillates, else 0)
   is not zero, `Fp_σ` is copied into `Fx_σ` and [`level_shift!`](@ref) shifts the copy with the
   input density `P_σ`; `Fp_σ` stays unshifted for the next mixing. `roothaan!` on the shifted
   copy, or on `Fp_σ`, with `X` gives `C_σ` and `ε_σ`; `occupations!` (the entropy terms of the
   channels are summed and kept for the next iteration) and `density!` give the output density
   `Pnew_σ`.
5. The next input density is `½Pnew_σ + ½P_σ` when `(sign_flips ≥ 2 || iter < 3)` and the
   DIIS extrapolation was not used, otherwise `Pnew_σ`.

The record holds the Frobenius norm of the DIIS errors of all channels together
(`√(Σ_σ ‖e_σ‖_F²)`), `max|ΔP|` over the entries of every channel's `Pnew_σ − P_σ`, and
`diis_used` when the extrapolation was used. A channel without electrons (`n_β = 0`)
has a zero density, so its DIIS errors are zero and its Fock matrix does not reach the energy.

`F` keeps the unmixed Fock matrices of the input densities, which [`resume_scf`](@ref)
diagonalizes after convergence. Iteration 0 stores the quantities of the floors in
`floor_inputs`. Returns the record of the iteration (1-based number). Allocates nothing.
"""
function scf_step!(st::SCFState{T, R, N}) where {T, R, N}
    o = st.options
    iter = st.iter
    nP, maxP = iter == 0 ? _norm_and_max(st.P) : (zero(T), zero(T))
    c = fock!(st.F, st.builder, st.P, st.C, st.occ)
    comps = EnergyComponents{T}(
        _core_energy(st.P, st.H), c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, c.field, st.entropy,
        st.Vnn,
    )
    energy = total(comps)
    iter == 0 && (st.floor_inputs = (energy, _frobenius(st.F), nP, maxP))
    dE = iter > 0 ? energy - st.energy_old : zero(T)
    stab = st.stabilizer
    _count_sign_flip!(stab, iter, dE)
    oscillating = _oscillating(stab, dE)
    o.auto_stabilize && stabilize!(stab, (st.diis,), energy, st.energy_old, iter, o)
    start = _diis_start(o, st.reference)
    d = _total_damping(o, stab)
    shift = _total_shift(o, stab, oscillating)
    g = _orbital_electrons(N)
    half = T(0.5)
    err2, dP, entropy = zero(T), zero(T), zero(T)
    for σ in 1:N
        err2 += _commutator!(st.err[σ], st.F[σ], st.P[σ], st.S, st.FP, st.FPS)
    end
    _judge_restart!(st, sqrt(err2))
    pos = _schedule_position(st)
    # Without the start-up iterations the matrix before the first is that first one, not the core Hamiltonian.
    iter == 0 && _skips_startup(st) && foreach(copyto!, st.Fp, st.F)
    attempted, used = false, false
    if o.diis === :cdiis
        push!(st.diis, st.F, st.err)
        if pos >= start
            attempted = true
            used = extrapolate!(st.Fx, st.diis, _max_coefficient_sum(st))
        end
    end
    for σ in 1:N
        P, Pn, F, Fx, Fp = st.P[σ], st.Pnew[σ], st.F[σ], st.Fx[σ], st.Fp[σ]
        C, ε, occ = st.C[σ], st.ε[σ], st.occ[σ]
        _mix!(st.reference, Fp, used ? Fx : F, st.H, pos, attempted, used, d)
        if iter > 0 && !iszero(shift)
            copyto!(Fx, Fp)
            level_shift!(Fx, st.Shalf, P, shift, st.ws)
            roothaan!(C, ε, Fx, st.X, st.ws)
        else
            roothaan!(C, ε, Fp, st.X, st.ws)
        end
        entropy += _occupy_channel!(occ, ε, C, st, σ, g)
        density!(Pn, C, occ, st.ws)
        for k in eachindex(P, Pn)
            dP = max(dP, abs(Pn[k] - P[k]))
        end
        mixP = (stab.sign_flips >= 2 || pos < STARTUP_ITERATIONS) && !used
        for k in eachindex(P, Pn)
            P[k] = mixP ? half * Pn[k] + half * P[k] : Pn[k]
        end
    end
    st.entropy = entropy
    st.components = comps
    st.energy_old = energy
    st.iter = iter + 1
    return IterationRecord{T}(iter + 1, energy, dE, sqrt(err2), dP, used)
end

function scf_step!(st::SCFState{T, RestrictedOpenReference, 2}) where {T}
    o = st.options
    iter = st.iter
    nP, maxP = iszero(iter) ? _norm_and_max(st.P) : (zero(T), zero(T))
    c = fock!(st.F, st.builder, st.P, st.C, st.occ)
    comps = EnergyComponents{T}(
        _core_energy(st.P, st.H), c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, c.field, st.entropy,
        st.Vnn,
    )
    energy = total(comps)
    iszero(iter) && (st.floor_inputs = (energy, _frobenius(st.F), nP, maxP))
    dE = iter > 0 ? energy - st.energy_old : zero(T)
    stab = st.stabilizer
    _count_sign_flip!(stab, iter, dE)
    oscillating = _oscillating(stab, dE)
    o.auto_stabilize && stabilize!(stab, (st.diis,), energy, st.energy_old, iter, o)
    d = _total_damping(o, stab)
    shift = _total_shift(o, stab, oscillating)
    nc, no = st.n_beta, st.n_alpha - st.n_beta
    C, ε, FR, e = st.C[1], st.ε[1], st.FR, st.err[1]
    mul!(st.SC, st.S, C)
    rohf_fock!(FR, st.R, st.F[1], st.F[2], C, st.SC, nc, no, o.rohf_canonicalization, st.ws)
    rohf_gradient!(e, st.R, nc, no)
    err2 = _sum_squares(e)
    _judge_restart!(st, sqrt(err2))
    pos = _schedule_position(st)
    attempted, used = false, false
    if o.diis === :cdiis
        push!(st.diis, FR, _rohf_diis_error!(st.R, e, st.Shalf, C, st.FP, st.FPS))
        if pos >= _diis_start(o, st.reference)
            attempted = true
            used = extrapolate!(st.Fx[1], st.diis, _max_coefficient_sum(st))
        end
    end
    Fx, Fp = st.Fx[1], st.Fp[1]
    # Without the start-up iterations the matrix before the first is that first one, not the core Hamiltonian.
    iter == 0 && _skips_startup(st) && copyto!(Fp, FR)
    _mix!(st.reference, Fp, used ? Fx : FR, st.H, pos, attempted, used, d)
    # The shift of the effective Fock matrix, +s on the virtual and +s/2 on the open orbitals, is
    # s/2 times the virtual projector of each spin: `Pnew` still holds the densities of `C`.
    if iter > 0 && !iszero(shift)
        copyto!(Fx, Fp)
        level_shift!(Fx, st.Shalf, st.Pnew[1], shift / 2, st.ws)
        level_shift!(Fx, st.Shalf, st.Pnew[2], shift / 2, st.ws)
        roothaan!(C, ε, Fx, st.X, st.ws)
    else
        roothaan!(C, ε, Fp, st.X, st.ws)
    end
    copyto!(st.C[2], C)
    copyto!(st.ε[2], ε)
    dP = zero(T)
    half = T(0.5)
    mixP = (stab.sign_flips >= 2 || pos < STARTUP_ITERATIONS) && !used
    for σ in 1:2
        P, Pn = st.P[σ], st.Pnew[σ]
        _occupy_channel!(st.occ[σ], ε, C, st, σ, 1)
        density!(Pn, C, st.occ[σ], st.ws)
        for k in eachindex(P, Pn)
            dP = max(dP, abs(Pn[k] - P[k]))
        end
        for k in eachindex(P, Pn)
            P[k] = mixP ? half * Pn[k] + half * P[k] : Pn[k]
        end
    end
    st.entropy = zero(T)
    st.components = comps
    st.energy_old = energy
    st.iter = iter + 1
    return IterationRecord{T}(iter + 1, energy, dE, sqrt(err2), dP, used)
end

# The orbitals, occupations and densities of the first iteration. A restricted open-shell run has
# one set of orbitals in both channels: a `GWHGuess` or `CoreGuess` fills channel 1 and copies it
# into channel 2, and the occupations are the aufbau ones of each channel.
_start!(::AbstractReference, P, C, ε, occ, g, S, H, X, ws, nelec, o) = _guess!(P, C, ε, occ, g, S, H, X, ws, nelec, o)
function _start!(::RestrictedOpenReference, P, C, ε, occ, g::Union{GWHGuess, CoreGuess}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    g isa GWHGuess ? gwh_guess!(C[1], ε[1], H, S, X, ws) : core_guess!(C[1], ε[1], H, X, ws)
    copyto!(C[2], C[1])
    copyto!(ε[2], ε[1])
    return _occupy!(P, C, ε, occ, ws, nelec, o)
end

# The mixed Fock matrix of a channel into `Fp`. A restricted run takes the oracle's schedule of
# `mix!` (`scf_cycle.rs:537-563`). An unrestricted run takes `F` as it is, the oracle's UHF rule
# (`uhf.rs:354-392`, no schedule); the schedule sends the O2 triplet from the core guess to a
# stationary state 0.24 Ha above the oracle's. Damping `d > 0` applies to both.
_mix!(::RestrictedReference, Fp, F, H, iter::Int, attempted::Bool, used::Bool, d) = mix!(Fp, F, H, iter, attempted, used, d)
function _mix!(::Union{UnrestrictedReference, RestrictedOpenReference}, Fp::Matrix{T}, F::Matrix{T}, H::Matrix{T}, iter::Int, attempted::Bool, used::Bool, d::T) where {T}
    d > 0 && return mix!(Fp, F, H, iter, attempted, used, d)
    return copyto!(Fp, F)
end

# The one-electron energy Σ_σ tr(P_σ, H) of the channels' densities.
function _core_energy(P::NTuple{N, Matrix{T}}, H::Matrix{T}) where {N, T}
    e = _tr_lower(P[1], H)
    for σ in 2:N
        e += _tr_lower(P[σ], H)
    end
    return e
end

# The DIIS error `FPS − SPF` into `e`, as `A − Aᵀ` with `A = (F P) S` (`SPF = (FPS)ᵀ` for symmetric
# F, P and S), using `FP` and `FPS` as scratch; returns the sum of its squared entries.
function _commutator!(e::Matrix{T}, F::Matrix{T}, P::Matrix{T}, S::Matrix{T}, FP::Matrix{T}, FPS::Matrix{T}) where {T}
    mul!(FP, F, P)
    mul!(FPS, FP, S)
    s = zero(T)
    for j in axes(e, 2), i in axes(e, 1)
        x = FPS[i, j] - FPS[j, i]
        e[i, j] = x
        s += x * x
    end
    return s
end

# The Frobenius norm of `A`, and of the matrices of a tuple taken together.
_frobenius(A::Matrix{T}) where {T} = sqrt(_sum_squares(A))
function _frobenius(t::Tuple{Matrix{T}, Vararg{Matrix{T}}}) where {T}
    s = zero(T)
    for A in t
        s += _sum_squares(A)
    end
    return sqrt(s)
end

function _sum_squares(A::Matrix{T}) where {T}
    s = zero(T)
    for x in A
        s += x * x
    end
    return s
end

"""
    resume_scf(st::SCFState; logger = Logger(devnull, devnull; verbosity = Silent),
               cancel = Threads.Atomic{Bool}(false)) -> SCFResult

Runs the iterations of `st`, which it mutates, from where they stand. Each iteration, numbered
`i` from 1, first throws `SCFCancelled("cancelled before iteration i")` when `cancel[]` is set, then
calls [`scf_step!`](@ref) (with `newton_below > 0`, an iteration after one with `‖FPS − SPF‖ <
newton_below` is instead a Newton step: the orbitals are rotated by a truncated-Newton step on the
orbital gradient with the Hessian products of [`orbital_hessian_product!`](@ref), the step length
halved from 1 until the energy falls; unrestricted and restricted open-shell Hartree–Fock only), pushes its record onto `st.history` and logs it at `Normal` on `logger`
(iteration, total energy, `|ΔE|`, `‖FPS − SPF‖`, `max|ΔP|`, and `DIIS` when the extrapolation was
used). The three floors (`energy_floor` of the first iteration's energy, `commutator_floor` of
`‖F‖_F` of its Fock matrices, `‖P‖_F` of its input densities (the matrices of all spin channels
taken together) and `‖S‖_F`, and `density_floor` of the largest entry of its input densities) are
evaluated, in the order energy, commutator, density, after
the first iteration and, until they pass, before every later one: with `auto_tolerances` each
threshold of the state becomes `FLOOR_MULTIPLE` times its floor, otherwise a threshold below its
floor throws an `ArgumentError`, so a state never iterates on below a floor.

The run stops at the first record, from iteration 2 on, with `|ΔE| < energy_tol`,
`‖FPS − SPF‖ < commutator_tol` and `max|ΔP| < density_tol` (`converge_all`), or by the oracle's rule
with `converge_all = false`: for a restricted run `|ΔE| < energy_tol`, or, from iteration 4 on,
either of the other two; for an unrestricted run `|ΔE| < energy_tol` alone. It then solves, per
spin channel, the Roothaan equations of the unmixed Fock matrix of that iteration's input density
and rebuilds the density from those orbitals; the result holds those densities, those Fock
matrices, the orbitals, their energies and occupations, the energy and energy terms of the
iteration and a copy of the history.

Throws `SCFNotConverged` with the numbers of the last record after `options.max_iterations`
iterations in all.

When it returns or throws it parks the worker pools of the builder (`park!`), so that the workers
sleep and use no CPU between calls; a later `resume_scf` releases them again, and a Fock build on
the builder outside `resume_scf` needs `unpark!(st.builder)` first.
"""
function resume_scf(
        st::SCFState; logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false),
    )
    try
        unpark!(st.builder)
        return _resume_scf(st, logger, cancel)
    finally
        # The workers of the builder sleep, and keep their threads, between Fock builds.
        park!(st.builder)
    end
end

function _resume_scf(st::SCFState{T}, logger::Logger, cancel::Threads.Atomic{Bool}) where {T}
    o = st.options
    batches = (0, 0)
    for i in (length(st.history) + 1):o.max_iterations
        cancel[] && throw(SCFCancelled(@msg("cancelled before iteration $(i)")))
        # A state that has iterated without passing the floor check (a caller that caught the floor
        # error, or called `scf_step!` itself) is checked before it iterates again.
        st.floors_checked || st.iter == 0 || _set_tolerances!(st)
        rec = _newton_due(st) ? _newton_iterate(st) : scf_step!(st)
        batches = batches .+ _host_batches(st.builder)
        push!(st.history, rec)
        _log_iteration(logger, rec)
        st.floors_checked || _set_tolerances!(st)
        if _converged(st.history, o, st.reference, (st.energy_tol, st.commutator_tol, st.density_tol))
            _log_host_batches(logger, batches)
            return _result(st)
        end
    end
    r = st.history[end]
    _log_host_batches(logger, batches)
    throw(
        SCFNotConverged(
            @msg("not converged after $(length(st.history)) iterations: E = $(Float64(r.energy)), ΔE = $(Float64(r.dE)), ‖[F,P]‖ = $(Float64(r.commutator)), max|ΔP| = $(Float64(r.dP))")
        )
    )
end

# `‖P‖_F` of the densities of all channels together and the largest |entry| among them.
function _norm_and_max(t::Tuple{Matrix{T}, Vararg{Matrix{T}}}) where {T}
    m = zero(T)
    for P in t, x in P
        m = max(m, abs(x))
    end
    return _frobenius(t), m
end

function _log_iteration(logger::Logger, r::IterationRecord)
    log_print(
        logger, Normal,
        "SCF iter " * fmt_int(r.iter, 3) * "  E = " * fmt_fixed(r.energy, 16, 12) * "  ΔE = " * fmt_exp(abs(r.dE), 3) *
            "  ‖[F,P]‖ = " * fmt_exp(r.commutator, 3) * "  max|ΔP| = " * fmt_exp(r.dP, 3) * (r.diis_used ? "  DIIS" : ""),
    )
    return nothing
end

# The thresholds from the floors of the first iteration's quantities; `floors_checked` is set once
# they pass. A run of an atom for the start guess refuses nothing, since the run of the molecule judges the thresholds that the user gave: one
# below the floor of the atom becomes the multiple of that floor which automatic thresholds have.
function _set_tolerances!(st::SCFState{T}) where {T}
    o = st.options
    n = size(st.S, 1)
    E1, nF, nP, maxP = st.floor_inputs
    fE = energy_floor(T, E1)
    fC = commutator_floor(T, n, nF, nP, _frobenius(st.S))
    fP = density_floor(T, n, maxP)
    if o.auto_tolerances
        m = T(FLOOR_MULTIPLE)
        st.energy_tol, st.commutator_tol, st.density_tol = m * fE, m * fC, m * fP
        st.floors_checked = true
        return st
    end
    if !isempty(st.spherical.counts)
        raised(tol, floor) = tol < floor ? T(FLOOR_MULTIPLE) * floor : tol
        st.energy_tol, st.commutator_tol, st.density_tol = raised(o.energy_tol, fE), raised(o.commutator_tol, fC), raised(o.density_tol, fP)
        st.floors_checked = true
        return st
    end
    o.energy_tol < fE && throw(
        ArgumentError(
            @msg("scf: energy_tol = $(Float64(o.energy_tol)) is below the resolvable floor $(Float64(fE)) of $(nameof(T)) for this system ($(energy_floor_c(T)) eps |E|, |E| = $(Float64(abs(E1))))")
        )
    )
    o.commutator_tol < fC && throw(
        ArgumentError(
            @msg("scf: commutator_tol = $(Float64(o.commutator_tol)) is below the resolvable floor $(Float64(fC)) of $(nameof(T)) for this system ($(commutator_floor_c(T)) n eps ‖F‖ ‖P‖ ‖S‖, n = $(n))")
        )
    )
    o.density_tol < fP && throw(
        ArgumentError(
            @msg("scf: density_tol = $(Float64(o.density_tol)) is below the resolvable floor $(Float64(fP)) of $(nameof(T)) for this system ($(density_floor_c(T)) n eps max|P|, n = $(n))")
        )
    )
    st.floors_checked = true
    return st
end

# Whether the last of `records` stops a run of the reference: `tol` holds the energy, commutator and
# density thresholds. Every run takes at least two iterations.
function _converged(
        records::AbstractVector{IterationRecord{T}}, o::SCFOptions{T}, ref::AbstractReference,
        tol::NTuple{3, T} = (o.energy_tol, o.commutator_tol, o.density_tol),
    ) where {T}
    isempty(records) && return false
    r = records[end]
    r.iter >= 2 || return false
    e, c, d = abs(r.dE) < tol[1], r.commutator < tol[2], r.dP < tol[3]
    return o.converge_all ? (e && c && d) : _oracle_stop(ref, r.iter, e, c, d)
end

# The oracle's stopping rule of each reference, given which criteria hold at 1-based iteration `i`.
_oracle_stop(::RestrictedReference, i::Int, e::Bool, c::Bool, d::Bool) = e || (i >= 4 && (c || d))
_oracle_stop(::UnrestrictedReference, i::Int, e::Bool, c::Bool, d::Bool) = e
_oracle_stop(::RestrictedOpenReference, i::Int, e::Bool, c::Bool, d::Bool) = e

# The result of a converged run: per channel the orbitals of the unmixed Fock matrix of the last
# input density and the density rebuilt from them.
function _result(st::SCFState{T, R, N}) where {T, R, N}
    g = _orbital_electrons(N)
    for σ in 1:N
        roothaan!(st.C[σ], st.ε[σ], st.F[σ], st.X, st.ws)
        _occupy_channel!(st.occ[σ], st.ε[σ], st.C[σ], st, σ, g)
        density!(st.Pnew[σ], st.C[σ], st.occ[σ], st.ws)
    end
    return SCFResult{R, N, T}(
        st.reference, st.history[end].energy, length(st.history), map(copy, st.Pnew), map(copy, st.F),
        map(copy, st.C), map(copy, st.ε), map(copy, st.occ), st.n_alpha, st.n_beta, st.components, copy(st.history),
    )
end

# The result of a converged restricted open-shell run: the orbitals of the effective Fock matrix of
# the last input densities, in both channels, and the densities rebuilt from them.
function _result(st::SCFState{T, RestrictedOpenReference, 2}) where {T}
    roothaan!(st.C[1], st.ε[1], st.FR, st.X, st.ws)
    copyto!(st.C[2], st.C[1])
    copyto!(st.ε[2], st.ε[1])
    for σ in 1:2
        _occupy_channel!(st.occ[σ], st.ε[1], st.C[1], st, σ, 1)
        density!(st.Pnew[σ], st.C[1], st.occ[σ], st.ws)
    end
    return SCFResult{RestrictedOpenReference, 2, T}(
        st.reference, st.history[end].energy, length(st.history), map(copy, st.Pnew), map(copy, st.F),
        map(copy, st.C), map(copy, st.ε), map(copy, st.occ), st.n_alpha, st.n_beta, st.components, copy(st.history),
    )
end

"""
    close(st::SCFState) -> nothing

Closes the state's Fock builder, which stops the worker pool it opened.
"""
function Base.close(st::SCFState)
    close(st.builder)
    return nothing
end

"""
    run_scf(ref, mol, bs::BasisSet{T}, method; options = SCFOptions{T}(), guess = DefaultGuess(),
            logger = Logger(devnull, devnull; verbosity = Silent), cancel = Threads.Atomic{Bool}(false),
            S = nothing, H = nothing, boys = boys!, boys_eri = boys, stability = :none, max_follow = 3,
            stability_max_products = 200)
        -> SCFResult

A whole run: the [`SCFState`](@ref) of the arguments, [`resume_scf`](@ref) on it, and `close` of
the state whether the run returns or throws. Throws the errors of both.

`stability` asks for the stability analysis of the converged result ([`stability`](@ref), Hartree–Fock
and Kohn–Sham), on the integrals of the run's own Fock builder, at `tol = √eps(T)`: `:check` logs the
report at `Normal` (a restricted result gets the RHF → RHF and the RHF → UHF analyses, an
unrestricted one the UHF → UHF analysis) and returns the result; `:follow` does the same, and when
the result is unstable it rotates the orbitals along the lowest mode, `C ← C exp(−λX)` with `X` the
mode's generator and `λ` the angle `jπ/32`, `j = 1, …, 16`, of the lowest energy, and reruns from
that `DensityGuess` (logged), at most `max_follow` times. Each analysis forms at most
`stability_max_products` Hessian–vector products; one that needs more throws a `NumericalError`
naming the option, so a large rotation space may need it raised. A result still unstable then throws
`SCFNotConverged` with the lowest eigenvalue; so does an RHF → UHF instability of a restricted run
under `:follow`, which a restricted run cannot follow (an unrestricted run follows it as a UHF → UHF
instability), and a mode along which no angle lowers the energy. `stability` other than `:none`,
`:check` or `:follow`, `max_follow < 0`, `stability_max_products < 1`, a stability request on
`RestrictedOpenReference()` (call `stability` on its result instead), or a stability request with another method than
`HartreeFock` and `KohnSham` throws an `ArgumentError` before anything is computed.
"""
function run_scf(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod;
        options::SCFOptions{T} = SCFOptions{T}(), guess = DefaultGuess(),
        logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false), S = nothing, H = nothing, boys::F = boys!,
        boys_eri::G = boys, stability::Symbol = :none, max_follow::Int = 3, stability_max_products::Int = 200,
    ) where {T <: AbstractFloat, F, G}
    start = _start_guess(guess, ref, T)
    return _run_scf(ref, mol, bs, _by_value(T, method), options, start, logger, cancel, S, H, boys, boys_eri, stability, max_follow, stability_max_products)
end

# `run_scf` after the guess has become a `StartGuess`.
function _run_scf(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod, options::SCFOptions{T}, start::StartGuess,
        logger::Logger, cancel::Threads.Atomic{Bool}, S, H, boys::F, boys_eri::G, stability::Symbol, max_follow::Int,
        stability_max_products::Int,
    ) where {T <: AbstractFloat, F, G}
    _check_stability_request(ref, stability, max_follow, stability_max_products, method)
    stability === :none ||
        return _run_with_stability(ref, mol, bs, method, start, stability, max_follow, stability_max_products, options, logger, cancel, S, H, boys, boys_eri)
    st = _checked_state(ref, mol, bs, method, options, start, S, H, logger, boys, boys_eri)
    try
        return resume_scf(st; logger, cancel)
    finally
        close(st)
    end
end
