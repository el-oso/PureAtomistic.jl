# The state of a self-consistent field run, its iteration `scf_step!`, the loop `resume_scf` and
# the whole run `run_scf`.

"""
    SCFState{T, R, N, B}

The buffers and progress of a self-consistent field run of reference `R` (`N = nspin(R())` spin
channels) with element type `T` and Fock builder `B`; [`SCFState`](@ref)`(ref, mol, bs, method; …)`
builds one. It holds the options, the builder, the electron counts, the overlap `S`, the core
Hamiltonian `H`, the orthogonalizer `X = S^{-1/2}` and `Shalf = S^{1/2}`, the nuclear repulsion
`Vnn`, an `EigenWorkspace`, one `DIIS` per channel, the [`Stabilizer`](@ref), and per channel the
input density `P` of the next iteration, the output density `Pnew`, the Fock matrix `F` of the
last input density (unmixed), the DIIS extrapolation `Fx`, the mixed Fock matrix `Fp` (the
previous mixed Fock matrix of the mixing schedule, `H` before the first iteration), the DIIS error
`err`, the orbitals `C`, energies `ε` and occupations `occ`. `history` holds one
[`IterationRecord`](@ref) per iteration of [`resume_scf`](@ref); `iter` is the number of
iterations taken, `energy_old` the energy of the last one, `entropy` the entropy term of the
occupations of `P`, `components` the energy terms of the last iteration, and `energy_tol`,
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
    const diis::NTuple{N, DIIS{T}}
    const stabilizer::Stabilizer{T}
    const P::NTuple{N, Matrix{T}}
    const Pnew::NTuple{N, Matrix{T}}
    const F::NTuple{N, Matrix{T}}
    const Fx::NTuple{N, Matrix{T}}
    const Fp::NTuple{N, Matrix{T}}
    const err::NTuple{N, Matrix{T}}
    const FP::Matrix{T}
    const FPS::Matrix{T}
    const C::NTuple{N, Matrix{T}}
    const ε::NTuple{N, Vector{T}}
    const occ::NTuple{N, Vector{T}}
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
   `NotImplemented("04-scf §EDIIS", …)`; an `UnrestrictedReference` or `smearing ≠ :none` throws
   `NotImplemented("04-scf §Algorithm", …)`. A restricted reference needs equal α and β electron counts (`System.nalpha`, `System.nbeta`).
2. `S` and `H`, when given, are checked to be `nao × nao` and copied through their axes into
   `Matrix{T}`; the missing ones are computed on a serial `OneElectronWorkspace(bs; boys)`: `S` by
   `overlap!`, `H` as the kinetic matrix plus the nuclear attraction (`kinetic!`,
   `nuclear_attraction!`, then `H .+= V`, as `core_hamiltonian` forms it).
3. `Vnn = T(nuclear_repulsion(mol))`; `X` and `Shalf` by `lowdin_orthogonalizer!` with
   `options.lenient`. When eigenvalues of `S` were raised to the threshold, a warning naming their
   count, the threshold and the smallest eigenvalue is logged on `logger`.
4. The guess: `DefaultGuess()` and `GWHGuess()` take the orbitals of `gwh_guess!`, `CoreGuess()`
   those of `core_guess!`, each with the integer occupations of `occupations!` and the density of
   `density!`; `DensityGuess(P, C, occ)` is copied (its spin-channel count must be `N` and its size
   `nao`).
5. One `DIIS{T}(nao, options.diis_subspace)` per channel, with the subspace as given.
6. Every other buffer of the state.
7. Last, the builder `fock_builder(method, ref, bs, mol, S, H; nworkers, memory_limit_bytes, boys,
   boys_eri)` from the options, which may open a worker pool; nothing after it can throw, so a
   throw of the constructor never leaves a pool open.

`boys` is the Boys function of the one-electron integrals and `boys_eri` that of the four-center
ones. Close the state with `close` when it is not run by [`run_scf`](@ref).

Throws the `NotImplemented` errors above; an `ArgumentError` for unequal α and β counts of a
restricted reference or a `DensityGuess` with another spin-channel count; a `DimensionMismatch`
when `S` or `H` is not `nao × nao` or a `DensityGuess` is not of size `nao`; and the errors of
`lowdin_orthogonalizer!`, the guesses and `fock_builder`.
"""
function SCFState(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod;
        options::SCFOptions{T} = SCFOptions{T}(), guess = DefaultGuess(), S = nothing, H = nothing,
        logger::Logger = Logger(devnull, devnull; verbosity = Silent), boys::F = boys!, boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    _check_built(ref, options)
    na, nb = nalpha(mol), nbeta(mol)
    na == nb || throw(ArgumentError(@msg("scf: a restricted reference needs equal α and β electron counts, got $(na) and $(nb)")))
    n = bs.nao
    _check_given(S, n, "S")
    _check_given(H, n, "H")
    Sm, Hm = _one_electron(bs, mol, S, H, boys)
    Vnn = T(nuclear_repulsion(mol))
    ws = EigenWorkspace{T}(n)
    X, Shalf = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n)
    lowdin_orthogonalizer!(X, Shalf, Sm, ws; lenient = options.lenient)
    ws.nfloored > 0 && _log_floored(logger, ws, n)
    nv = _channels(ref)
    mats() = ntuple(_ -> zeros(T, n, n), nv)
    vecs() = ntuple(_ -> zeros(T, n), nv)
    P, C, ε, occ = mats(), mats(), vecs(), vecs()
    nelec = (na + nb,)
    entropy = _guess!(P, C, ε, occ, guess, Sm, Hm, X, ws, nelec, options)
    diis = ntuple(_ -> DIIS{T}(n, options.diis_subspace), nv)
    Fp = ntuple(_ -> copy(Hm), nv)
    z = zero(T)
    comps = EnergyComponents{T}(z, z, z, z, z, z, z, z, z, z)
    tols = options.auto_tolerances ? (z, z, z) : (options.energy_tol, options.commutator_tol, options.density_tol)
    Pnew, Fs, Fx, err = mats(), mats(), mats(), mats()
    FP, FPS = zeros(T, n, n), zeros(T, n, n)
    stab, history = Stabilizer{T}(), IterationRecord{T}[]
    # The builder may open a worker pool, so it comes after every allocation and check.
    builder = fock_builder(
        method, ref, bs, mol, Sm, Hm; nworkers = options.nworkers, memory_limit_bytes = options.memory_limit_bytes,
        boys, boys_eri,
    )
    return SCFState{T, typeof(ref), length(P), typeof(builder)}(
        ref, options, builder, na, nb, nelec, Sm, Hm, X, Shalf, Vnn, ws, diis, stab, P, Pnew, Fs, Fx, Fp, err, FP, FPS,
        C, ε, occ, history, 0, z, entropy, comps, tols..., (z, z, z, z), false,
    )
end

# The spin channels of a reference.
_channels(::RestrictedReference) = Val(1)

# Options and references that later parts of the module build.
function _check_built(ref::AbstractReference, o::SCFOptions)
    o.diis in (:ediis, :adiis) &&
        throw(NotImplemented("04-scf §EDIIS", @msg("diis = :$(o.diis) is not built; use :cdiis or :none")))
    ref isa UnrestrictedReference && throw(NotImplemented("04-scf §Algorithm", "the unrestricted reference is not built"))
    o.smearing === :none || throw(NotImplemented("04-scf §Algorithm", @msg("smearing = :$(o.smearing) is not built")))
    return nothing
end

_check_given(::Nothing, n::Int, name::String) = nothing
function _check_given(A::AbstractMatrix, n::Int, name::String)
    size(A) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: SCFState needs $(name) of size $(n) × $(n), got $(size(A, 1)) × $(size(A, 2))")))
    return nothing
end

# S and H as `Matrix{T}`: the given ones copied through their axes, the others computed.
function _one_electron(bs::BasisSet{T}, mol::Molecule, S, H, boys::F) where {T, F}
    n = bs.nao
    Sm, Hm = Matrix{T}(undef, n, n), Matrix{T}(undef, n, n)
    if isnothing(S) || isnothing(H)
        ows = OneElectronWorkspace(bs; boys)
        isnothing(S) && overlap!(Sm, bs, ows)
        if isnothing(H)
            V = Matrix{T}(undef, n, n)
            kinetic!(Hm, bs, ows)
            nuclear_attraction!(V, bs, mol, ows)
            Hm .+= V
        end
        close(ows)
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
function _guess!(P, C, ε, occ, ::Union{DefaultGuess, GWHGuess}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    gwh_guess!(C[1], ε[1], H, S, X, ws)
    return _occupy!(P, C, ε, occ, ws, nelec, o)
end

function _guess!(P, C, ε, occ, ::CoreGuess, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {T}
    core_guess!(C[1], ε[1], H, X, ws)
    return _occupy!(P, C, ε, occ, ws, nelec, o)
end

function _guess!(P, C, ε, occ, g::DensityGuess{M}, S, H, X, ws::EigenWorkspace{T}, nelec, o) where {M, T}
    M == length(P) ||
        throw(ArgumentError(@msg("scf: a DensityGuess of $(M) spin channels for a reference of $(length(P))")))
    size(g.P[1], 1) == ws.n ||
        throw(DimensionMismatch(@msg("scf: a DensityGuess of size $(size(g.P[1], 1)) for a basis of $(ws.n) functions")))
    for s in 1:M
        copyto!(P[s], g.P[s])
        copyto!(C[s], g.C[s])
        copyto!(occ[s], g.occ[s])
    end
    return zero(T)
end

function _occupy!(P, C, ε, occ, ws::EigenWorkspace{T}, nelec, o) where {T}
    entropy = occupations!(occ[1], ε[1], nelec[1], 2, o, ws)
    density!(P[1], C[1], occ[1], ws)
    return entropy
end

"""
    scf_step!(st::SCFState{T, RestrictedReference}) -> IterationRecord{T}

One iteration of a restricted run, with `iter = st.iter` (0-based):

1. `F = fock!` of the input density `P`; the energy terms are those of the builder with
   `one_electron = tr(P, H)` (the lower-triangle trace of the builder), `entropy = st.entropy` and
   `nuclear = Vnn`, and the energy is their [`total`](@ref); `ΔE` is the change from the last
   iteration (zero at iteration 0). The [`Stabilizer`](@ref) counts the sign flips of ΔE, after
   which the iteration oscillates when `sign_flips ≥ 8` and `|ΔE| > 0.1`; then, with
   `auto_stabilize`, [`stabilize!`](@ref) runs on the energy.
2. The DIIS error `FPS − SPF`, formed as `A − Aᵀ` with `A = (F P) S`, and its Frobenius norm.
3. With `diis = :cdiis` the pair `(F, error)` is pushed, and from iteration `diis_start[1]` on
   `extrapolate!` is tried.
4. [`mix!`](@ref) forms the mixed Fock matrix in `Fp` by the oracle's schedule, or with the
   damping `d` when it is positive: `options.damping` until the stabilizer has added damping, then
   `min(options.damping + stab.damping, 0.9)`. From iteration 1 on, when the level shift
   `options.level_shift + s_osc + stab.shift` (`s_osc = 0.2` when the iteration oscillates, else 0)
   is not zero, `Fp` is copied into `Fx` and [`level_shift!`](@ref) shifts the copy with the input
   density `P`; `Fp` stays unshifted for the next mixing. `roothaan!` on the shifted copy, or on
   `Fp`, with `X` gives `C` and `ε`; `occupations!` (the entropy term is kept for the next
   iteration) and `density!` give the output density `Pnew`, and `max|ΔP| = max |Pnew − P|`.
5. The next input density is `½Pnew + ½P` when `(sign_flips ≥ 2 || iter < 3)` and the DIIS
   extrapolation was not used, otherwise `Pnew`.

`F` keeps the unmixed Fock matrix of the input density, which [`resume_scf`](@ref) diagonalizes
after convergence. Iteration 0 stores the quantities of the floors in `floor_inputs`. Returns the record of the iteration (1-based number). Allocates nothing.
"""
function scf_step!(st::SCFState{T, RestrictedReference}) where {T}
    o = st.options
    iter = st.iter
    P, Pn, F, Fx, Fp, e = st.P[1], st.Pnew[1], st.F[1], st.Fx[1], st.Fp[1], st.err[1]
    C, ε, occ = st.C[1], st.ε[1], st.occ[1]
    nP, maxP = iter == 0 ? _norm_and_max(P) : (zero(T), zero(T))
    c = fock!(st.F, st.builder, st.P, st.C, st.occ)
    comps = EnergyComponents{T}(
        _tr_lower(P, st.H), c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, c.field, st.entropy, st.Vnn,
    )
    energy = total(comps)
    iter == 0 && (st.floor_inputs = (energy, _frobenius(F), nP, maxP))
    dE = iter > 0 ? energy - st.energy_old : zero(T)
    stab = st.stabilizer
    _count_sign_flip!(stab, iter, dE)
    oscillating = _oscillating(stab, dE)
    o.auto_stabilize && stabilize!(stab, st.diis, energy, st.energy_old, iter, o)
    commutator = _commutator!(e, F, P, st.S, st.FP, st.FPS)
    attempted, used = false, false
    if o.diis === :cdiis
        push!(st.diis[1], F, e)
        if iter >= o.diis_start[1]
            attempted = true
            used = extrapolate!(Fx, st.diis[1])
        end
    end
    mix!(Fp, used ? Fx : F, st.H, iter, attempted, used, _total_damping(o, stab))
    shift = _total_shift(o, stab, oscillating)
    if iter > 0 && !iszero(shift)
        copyto!(Fx, Fp)
        level_shift!(Fx, st.Shalf, P, shift, st.ws)
        roothaan!(C, ε, Fx, st.X, st.ws)
    else
        roothaan!(C, ε, Fp, st.X, st.ws)
    end
    st.entropy = occupations!(occ, ε, st.nelec[1], 2, o, st.ws)
    density!(Pn, C, occ, st.ws)
    dP = zero(T)
    for k in eachindex(P, Pn)
        dP = max(dP, abs(Pn[k] - P[k]))
    end
    half = T(0.5)
    mixP = (stab.sign_flips >= 2 || iter < 3) && !used
    for k in eachindex(P, Pn)
        P[k] = mixP ? half * Pn[k] + half * P[k] : Pn[k]
    end
    st.components = comps
    st.energy_old = energy
    st.iter = iter + 1
    return IterationRecord{T}(iter + 1, energy, dE, commutator, dP, used)
end

# The DIIS error `FPS − SPF` into `e`, as `A − Aᵀ` with `A = (F P) S` (`SPF = (FPS)ᵀ` for symmetric
# F, P and S), using `FP` and `FPS` as scratch; returns its Frobenius norm.
function _commutator!(e::Matrix{T}, F::Matrix{T}, P::Matrix{T}, S::Matrix{T}, FP::Matrix{T}, FPS::Matrix{T}) where {T}
    mul!(FP, F, P)
    mul!(FPS, FP, S)
    s = zero(T)
    for j in axes(e, 2), i in axes(e, 1)
        x = FPS[i, j] - FPS[j, i]
        e[i, j] = x
        s += x * x
    end
    return sqrt(s)
end

# The Frobenius norm of `A`.
function _frobenius(A::Matrix{T}) where {T}
    s = zero(T)
    for x in A
        s += x * x
    end
    return sqrt(s)
end

"""
    resume_scf(st::SCFState; logger = Logger(devnull, devnull; verbosity = Silent),
               cancel = Threads.Atomic{Bool}(false)) -> SCFResult

Runs the iterations of `st`, which it mutates, from where they stand. Each iteration, numbered
`i` from 1, first throws `SCFCancelled("cancelled before iteration i")` when `cancel[]` is set, then
calls [`scf_step!`](@ref), pushes its record onto `st.history` and logs it at `Normal` on `logger`
(iteration, total energy, `|ΔE|`, `‖FPS − SPF‖`, `max|ΔP|`, and `DIIS` when the extrapolation was
used). The three floors (`energy_floor` of the first iteration's energy, `commutator_floor` of
`‖F‖_F` of its Fock matrix, `‖P‖_F` of its input density and `‖S‖_F`, and `density_floor` of the
largest entry of its input density) are evaluated, in the order energy, commutator, density, after
the first iteration and, until they pass, before every later one: with `auto_tolerances` each
threshold of the state becomes `FLOOR_MULTIPLE` times its floor, otherwise a threshold below its
floor throws an `ArgumentError`, so a state never iterates on below a floor.

The run stops at the first record, from iteration 2 on, with `|ΔE| < energy_tol`,
`‖FPS − SPF‖ < commutator_tol` and `max|ΔP| < density_tol` (`converge_all`), or by the oracle's rule
with `converge_all = false`: `|ΔE| < energy_tol`, or, from iteration 4 on, either of the other two.
It then solves the Roothaan equations of the unmixed Fock matrix of that iteration's input density
and rebuilds the density from those orbitals; the result holds that density, that Fock matrix, the
orbitals, their energies and occupations, the energy and energy terms of the iteration and a copy
of the history.

Throws `SCFNotConverged` with the numbers of the last record after `options.max_iterations`
iterations in all.
"""
function resume_scf(
        st::SCFState{T}; logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false),
    ) where {T}
    o = st.options
    for i in (length(st.history) + 1):o.max_iterations
        cancel[] && throw(SCFCancelled(@msg("cancelled before iteration $(i)")))
        # A state that has iterated without passing the floor check (a caller that caught the floor
        # error, or called `scf_step!` itself) is checked before it iterates again.
        st.floors_checked || st.iter == 0 || _set_tolerances!(st)
        rec = scf_step!(st)
        push!(st.history, rec)
        _log_iteration(logger, rec)
        st.floors_checked || _set_tolerances!(st)
        _converged(st.history, o, st.reference, (st.energy_tol, st.commutator_tol, st.density_tol)) && return _result(st)
    end
    r = st.history[end]
    throw(
        SCFNotConverged(
            @msg("not converged after $(length(st.history)) iterations: E = $(Float64(r.energy)), ΔE = $(Float64(r.dE)), ‖[F,P]‖ = $(Float64(r.commutator)), max|ΔP| = $(Float64(r.dP))")
        )
    )
end

# `‖P‖_F` and the largest |entry| of `P`.
function _norm_and_max(P::Matrix{T}) where {T}
    m = zero(T)
    for x in P
        m = max(m, abs(x))
    end
    return _frobenius(P), m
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
# they pass.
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

# Whether the last of `records` stops a restricted run: `tol` holds the energy, commutator and
# density thresholds. Every run takes at least two iterations.
function _converged(
        records::AbstractVector{IterationRecord{T}}, o::SCFOptions{T}, ::RestrictedReference,
        tol::NTuple{3, T} = (o.energy_tol, o.commutator_tol, o.density_tol),
    ) where {T}
    isempty(records) && return false
    r = records[end]
    r.iter >= 2 || return false
    e, c, d = abs(r.dE) < tol[1], r.commutator < tol[2], r.dP < tol[3]
    return o.converge_all ? (e && c && d) : (e || (r.iter >= 4 && (c || d)))
end

# The result of a converged restricted run: the orbitals of the unmixed Fock matrix of the last
# input density and the density rebuilt from them.
function _result(st::SCFState{T, RestrictedReference}) where {T}
    C, ε, occ, Pn, F = st.C[1], st.ε[1], st.occ[1], st.Pnew[1], st.F[1]
    roothaan!(C, ε, F, st.X, st.ws)
    occupations!(occ, ε, st.nelec[1], 2, st.options, st.ws)
    density!(Pn, C, occ, st.ws)
    return SCFResult{RestrictedReference, 1, T}(
        st.reference, st.history[end].energy, length(st.history), (copy(Pn),), (copy(F),), (copy(C),), (copy(ε),),
        (copy(occ),), st.n_alpha, st.n_beta, st.components, copy(st.history),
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
            S = nothing, H = nothing, boys = boys!, boys_eri = boys) -> SCFResult

A whole run: the [`SCFState`](@ref) of the arguments, [`resume_scf`](@ref) on it, and `close` of
the state whether the run returns or throws. Throws the errors of both.
"""
function run_scf(
        ref::AbstractReference, mol::Molecule, bs::BasisSet{T}, method::AbstractMethod;
        options::SCFOptions{T} = SCFOptions{T}(), guess = DefaultGuess(),
        logger::Logger = Logger(devnull, devnull; verbosity = Silent),
        cancel::Threads.Atomic{Bool} = Threads.Atomic{Bool}(false), S = nothing, H = nothing, boys::F = boys!,
        boys_eri::G = boys,
    ) where {T <: AbstractFloat, F, G}
    st = SCFState(ref, mol, bs, method; options, guess, S, H, logger, boys, boys_eri)
    try
        return resume_scf(st; logger, cancel)
    finally
        close(st)
    end
end
