"""
    SaddleResult{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms, hessian, negative_eigenvalues)

The outcome of [`saddle_point`](@ref): the fields of [`OptimizationResult`](@ref) (`reason` is
`:converged`, `:max_steps` or `:wrong_index`), the final Cartesian Hessian model `hessian`
(`3N × 3N`, Ha/bohr², the exact Hessian of the start carried along by Bofill updates) and the number
`negative_eigenvalues` of its eigenvalues below `−τ` in the reduced space of the final geometry.
"""
struct SaddleResult{T <: AbstractFloat}
    converged::Bool
    reason::Symbol
    energy::T
    geometry::Matrix{T}
    steps::Int
    evaluations::Int
    energies::Vector{T}
    gnorms::Vector{T}
    hessian::Matrix{T}
    negative_eigenvalues::Int
    SaddleResult{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms, hessian, negative_eigenvalues) where {T} =
        new{T}(converged, reason, energy, geometry, steps, evaluations, energies, gnorms, hessian, negative_eigenvalues)
end

# The threshold of the index: an eigenvalue `b` of the reduced Hessian counts as negative when
# `b < −τ`, with `τ = SADDLE_TAU_FACTOR eps(T) max|b|`. The modes that carry no curvature (the
# rotations about a frozen atom, which the rigid-motion columns do not remove) have residual
# eigenvalues of at most 3.54 eps max|b| in models of 6 atoms with one frozen atom, over 40 seeds in both
# precisions; the factor is that bound rounded up.
const SADDLE_TAU_FACTOR = 4

function _index_threshold(b::AbstractVector{T}) where {T}
    bmax = zero(T)
    for x in b
        bmax = max(bmax, abs(x))
    end
    return SADDLE_TAU_FACTOR * eps(T) * bmax
end

# Everything a search holds: the molecule moved in place, the geometry `X` and the trial `Xn`, the
# energy `E` and the gradient `G` with its flat copy `g`, the Cartesian Hessian model `H`, and the
# buffers of the reduced space (`gz`, `hz`, `wz` and the P-RFO workspace `pws`, all of the dimension
# of the last reduction).
mutable struct _SaddleRun{T <: AbstractFloat, F}
    const evaluator::F
    const mol::Molecule{T, Vector{Atom{T}}}
    const cs::Vector{Constraint{T}}
    const cws::ConstraintWorkspace{T}
    const rws::ReducedWorkspace{T}
    const bws::PRFOWorkspace{T}
    const masses::Vector{T}
    const X::Matrix{T}
    const Xn::Matrix{T}
    const G::Matrix{T}
    const Gp::Matrix{T}
    const g::Vector{T}
    const s::Vector{T}
    const y::Vector{T}
    const hc::Vector{T}
    const vprev::Vector{T}
    const H::Matrix{T}
    const max_trust::T
    pws::PRFOWorkspace{T}
    gz::Vector{T}
    hz::Vector{T}
    wz::Vector{T}
    E::T
    trust::T
    hasprev::Bool
    evaluations::Int
end

# The bytes of a search over `n` atoms with `m` constraint rows: the reduction workspace, four
# `3n × 3n` matrices (the Hessian model, the eigenvector matrices of the Bofill workspace and of the
# P-RFO workspace of the reduced space, which has at most `3n` modes, and the Hessian copied into the
# result), about `22 · 3n` entries of vectors and `3n × n` arrays, the model Hessian workspace
# (`4n` entries), the constraint workspace and 2048 bytes for the headers of the arrays and structs
# (`Base.summarysize` counts them).
function _saddle_bytes(::Type{T}, n::Int, m::Int) where {T}
    N = 3n
    return _reduced_bytes(T, n, m) + sizeof(T) * (4 * N^2 + 22 * N + 8) + _constraint_bytes(T, n, m) + 2048
end

# The atoms of `mol` moved in place to the positions `X`.
function _place_atoms!(mol::Molecule{T}, X::AbstractMatrix{T}) where {T}
    atoms = mol.atoms
    for a in eachindex(atoms)
        p = atoms[a]
        atoms[a] = Atom{T}(p.Z, p.symbol, SVector{3, T}(X[1, a], X[2, a], X[3, a]), p.ghost, p.mass)
    end
    return nothing
end

# The energy of `evaluator` at the geometry of `mol` and its gradient as a new `3 × natom` matrix. The
# user's evaluator is called here and in `saddle_point` only, so the in-place steps below take its results
# as arguments.
function _saddle_evaluate(evaluator, mol::Molecule{T}, natom::Int) where {T}
    res = evaluator(mol)
    E = T(res[1])
    isfinite(E) || throw(ArgumentError(@msg("geometry: the evaluator returned the energy $(Float64(E))")))
    Gr = res[2]::AbstractMatrix
    size(Gr) == (3, natom) ||
        throw(DimensionMismatch(@msg("geometry: the evaluator's gradient must be 3 × $(natom), got $(size(Gr, 1)) × $(size(Gr, 2))")))
    r0, c0 = firstindex(Gr, 1), firstindex(Gr, 2)
    G = Matrix{T}(undef, 3, natom)
    for a in 1:natom, k in 1:3
        G[k, a] = Gr[r0 + k - 1, c0 + a - 1]
    end
    return E, G
end

# The first evaluation of a run: its energy `E` and gradient `G`.
function _saddle_start!(run::_SaddleRun{T}, E::T, G::Matrix{T}) where {T}
    run.E = E
    run.evaluations = 1
    copyto!(run.G, G)
    for a in axes(G, 2), k in 1:3
        run.g[3 * (a - 1) + k] = G[k, a]
    end
    return run
end

# The buffers of the reduced space of dimension `nz`: the P-RFO workspace and the vectors `gz`, `hz`, `wz`.
_saddle_buffers(::Type{T}, nz::Int) where {T} = (PRFOWorkspace{T}(nz), zeros(T, nz), zeros(T, nz), zeros(T, nz))

# The exact Hessian of `mol`; a missing evaluator is refused here, where the call on `Nothing` is a method of its own.
_exact_hessian(f, mol) = f(mol)
_exact_hessian(::Nothing, mol) = throw(ArgumentError(@msg("geometry: hessian = :exact needs a hessian evaluator, got nothing")))

# The symmetrized Hessian `Hr` of a caller into `H`.
function _load_hessian!(H::Matrix{T}, Hr::AbstractMatrix) where {T}
    N = size(H, 1)
    size(Hr) == (N, N) ||
        throw(DimensionMismatch(@msg("geometry: the Hessian must be $(N) × $(N), got $(size(Hr, 1)) × $(size(Hr, 2))")))
    r0, c0 = firstindex(Hr, 1), firstindex(Hr, 2)
    for j in 1:N, i in 1:N
        v = (T(Hr[r0 + i - 1, c0 + j - 1]) + T(Hr[r0 + j - 1, c0 + i - 1])) / 2
        isfinite(v) || throw(ArgumentError(@msg("geometry: the Hessian has a non-finite entry at ($(i), $(j))")))
        H[i, j] = v
    end
    return H
end

# The gradient in the reduced space `Z` into `gz` and its projection into `Gp`; the buffers have the
# reduced dimension.
function _saddle_project!(run::_SaddleRun{T}, Z) where {T}
    nz = size(Z, 2)
    for j in 1:nz
        s = zero(T)
        for i in eachindex(run.g)
            s += Z[i, j] * run.g[i]
        end
        run.gz[j] = s
    end
    fill!(run.hc, zero(T))
    for j in 1:nz, i in eachindex(run.hc)
        run.hc[i] += Z[i, j] * run.gz[j]
    end
    for a in axes(run.Gp, 2), k in 1:3
        run.Gp[k, a] = run.hc[3 * (a - 1) + k]
    end
    return run
end

# The followed mode among the modes whose eigenvalue exceeds `τ` in magnitude (the rotations about a
# frozen atom have none): the `mode`-th lowest at the first geometry, afterwards the eigenvector of
# largest overlap with the mode followed before. The column of `V` is given the sign for which the
# largest-magnitude component of its Cartesian form is positive, and that form is kept in `vprev`.
function _followed_mode!(run::_SaddleRun{T}, b, V, Z, mode::Int, τ::T) where {T}
    nz = length(b)
    p = 0
    if run.hasprev
        for j in 1:nz
            s = zero(T)
            for i in eachindex(run.vprev)
                s += Z[i, j] * run.vprev[i]
            end
            run.wz[j] = s
        end
        best = -one(T)
        for i in 1:nz
            abs(b[i]) > τ || continue
            s = zero(T)
            for j in 1:nz
                s += V[j, i] * run.wz[j]
            end
            if abs(s) > best
                best = abs(s)
                p = i
            end
        end
    else
        count = 0
        for i in 1:nz
            if abs(b[i]) > τ
                count += 1
                count == mode && (p = i)
            end
        end
        p > 0 ||
            throw(ArgumentError(@msg("geometry: mode must be at most the number of modes with curvature, $(count), got $(mode)")))
    end
    p > 0 || throw(ErrorException(@msg("geometry: the reduced Hessian has no mode with curvature")))
    vmax, sgn = zero(T), one(T)
    for i in eachindex(run.vprev)
        s = zero(T)
        for j in 1:nz
            s += Z[i, j] * V[j, p]
        end
        run.vprev[i] = s
        if abs(s) > vmax
            vmax = abs(s)
            sgn = sign(s)
        end
    end
    if sgn < 0
        for j in 1:nz
            V[j, p] = -V[j, p]
        end
        for i in eachindex(run.vprev)
            run.vprev[i] = -run.vprev[i]
        end
    end
    run.hasprev = true
    return p
end

# One P-RFO step from the current geometry: the step, the constraints restored, the new geometry in
# `Xn` and the step in `s`. Returns the step length and the predicted energy change.
function _saddle_step!(run::_SaddleRun{T}, b, V, Z, p::Int, kick::Bool, tau::T, force_floor::T) where {T}
    h, predicted = prfo_step!(run.hz, run.pws, b, V, run.gz, p, run.trust; kick, force_floor, tau)
    steplen = zero(T)
    for x in h
        steplen = hypot(steplen, x)
    end
    fill!(run.hc, zero(T))
    for j in axes(Z, 2), i in eachindex(run.hc)
        run.hc[i] += Z[i, j] * h[j]
    end
    for a in axes(run.X, 2), k in 1:3
        run.Xn[k, a] = run.X[k, a] + run.hc[3 * (a - 1) + k]
    end
    isempty(run.cs) || restore_constraints!(run.Xn, run.cs, run.cws) ||
        throw(ErrorException(@msg("geometry: the restore cannot move the step onto the constraints")))
    for a in axes(run.X, 2), k in 1:3
        run.s[3 * (a - 1) + k] = run.Xn[k, a] - run.X[k, a]
    end
    return steplen, predicted
end

# The evaluation `(En, G)` at the new geometry taken into the run: the gradient change, the trust radius
# and the Bofill update.
function _saddle_accept!(run::_SaddleRun{T}, En::T, G::Matrix{T}, steplen::T, predicted::T) where {T}
    run.evaluations += 1
    copyto!(run.G, G)
    for a in axes(G, 2), k in 1:3
        i = 3 * (a - 1) + k
        run.y[i] = G[k, a] - run.g[i]
        run.g[i] = G[k, a]
    end
    ratio = iszero(predicted) ? one(T) : (En - run.E) / predicted
    run.trust = _trust_update(run.trust, ratio, steplen; tmax = run.max_trust)
    bofill_update!(run.H, run.bws, run.s, run.y)
    return run
end

"""
    saddle_point(evaluator, hessian_evaluator, mol::Molecule; mode = 1, trust = 0.1, max_trust = 0.3,
                 hessian = :exact, constraints = Constraint{T}[], options = OptimizationOptions{T}(),
                 log = nothing, trajectory = nothing, memory_limit_bytes = 2^31) -> SaddleResult

Search for a first-order saddle point from `mol` by partitioned rational-function optimization
([`prfo_step!`](@ref)) in Cartesian coordinates, driven by `evaluator(mol) -> (E, G)` with `G` the
`3 × natom` gradient (Ha/bohr) and, for `hessian = :exact`, `hessian_evaluator(mol) -> H`, a
`3N × 3N` matrix (Ha/bohr², coordinate `3(a − 1) + k`) called once at the start. With `hessian = :model`
the start is the simplified Lindh model ([`model_hessian!`](@ref)) and `hessian_evaluator` is not
called (it may be `nothing`). After the start the Hessian changes by Bofill updates ([`bofill_update!`](@ref)) only.

Each step works in the space orthogonal to the rigid motions and the constraint rows (`_reduced_eigen!`
reduces the Hessian there, with no projection of its null space), takes the P-RFO step along the
followed mode (`mode`-th lowest at the start, then the mode of largest overlap with the previous one)
and minimizes along the others, restores the constraints ([`restore_constraints!`](@ref)), and
updates the trust radius from the ratio of the actual to the predicted energy change: halved below
`0.25` or above `2`, doubled up to `max_trust` between `0.75` and `1.25` after a step longer than
`0.9` of it. Every step is accepted. A frozen atom removes the translations and leaves the rotations
about it, whose curvature is zero, in the search space.

The oracle tests the gradient only. QuantumEngine also requires exactly one negative eigenvalue of its Hessian model. With `hessian = :model` that model is the Bofill-updated Lindh model, so `negative_eigenvalues` does not establish a first-order saddle; an exact Hessian at the final geometry does. With `hessian = :model` no step is taken along a mode with zero gradient, as in the oracle.

The search stops when `converged(options, state)` holds on the gradient in the reduced space (with
`require_all = false` the oracle's `‖g‖ < grad_tol`) **and** the reduced Hessian has exactly one
eigenvalue below `−τ`, `τ = 4 eps(T) max|b|`, under every `hessian` and `require_all`. With
`hessian = :exact`, a converged gradient at a point of index zero whose component along the followed
mode is within `options.grad_tol` takes a step of the trust radius uphill along that mode (the kick). Where the
followed mode is not negative, a followed component within `options.grad_tol` counts as zero and takes no step, as
an SCF gradient carries asymmetry of the order of its convergence error; the other modes still step. A
converged gradient at any other index than one, with no kick taken, ends the search with
`reason = :wrong_index` and `converged = false`; that needs no kick: index two or more under either
`hessian`, and index zero under `hessian = :model`. With `require_all = false` an energy-only stop at an index other than one is not a transition state, so the search keeps stepping until the gradient test holds or `max_steps` is reached. The result has `reason = :max_steps` and
`converged = false` when `options.max_steps` steps do not suffice. An error raised while taking a step,
the evaluator's among them, stops the run as an [`OptimizationStepError`](@ref) naming the step. With `log` an `IO`, one
[`write_opt_line`](@ref) per point, and with `trajectory` an `IO`, one [`write_trajectory_frame`](@ref).

Throws an `ArgumentError` for `hessian` other than `:exact` or `:model`, for a `mode` outside the
reduced space, for `trust` or `max_trust` that are not positive with `trust ≤ max_trust`, for
constraint atoms outside `mol` and for buffers that exceed `memory_limit_bytes`.
"""
function saddle_point(
        evaluator::E, hessian_evaluator::HE, mol::Molecule{T}; mode::Integer = 1, trust::Real = 0.1, max_trust::Real = 0.3,
        hessian::Symbol = :exact, constraints::AbstractVector{Constraint{T}} = Constraint{T}[],
        options::OptimizationOptions{T} = OptimizationOptions{T}(), log::Union{Nothing, Base.IO} = nothing,
        trajectory::Union{Nothing, Base.IO} = nothing, memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat, E, HE}
    hessian in (:exact, :model) ||
        throw(ArgumentError(@msg("geometry: hessian must be :exact or :model, got :$(hessian)")))
    mode >= 1 || throw(ArgumentError(@msg("geometry: mode must be at least 1, got $(mode)")))
    trust > 0 && max_trust >= trust ||
        throw(ArgumentError(@msg("geometry: the trust radii must satisfy 0 < trust ≤ max_trust, got $(Float64(trust)) and $(Float64(max_trust))")))
    tmol = _template(mol)
    n = length(tmol.atoms)
    n >= 1 || throw(ArgumentError(@msg("geometry: the molecule has no atoms")))
    N = 3n
    cs = Vector{Constraint{T}}(undef, length(constraints))
    for (k, c) in enumerate(constraints)
        cs[k] = c
    end
    _check_constraint_atoms(cs, n)
    nrows = _row_count(cs)
    _check_memory("saddle_point", _saddle_bytes(T, n, nrows), memory_limit_bytes)
    run = _SaddleRun{T, typeof(evaluator)}(
        evaluator, tmol, cs, ConstraintWorkspace{T}(isempty(cs) ? 0 : n, nrows; memory_limit_bytes),
        ReducedWorkspace{T}(n, nrows), PRFOWorkspace{T}(N), ones(T, n), _coordinates(tmol), zeros(T, 3, n),
        zeros(T, 3, n), zeros(T, 3, n), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N),
        zeros(T, N, N), T(max_trust), PRFOWorkspace{T}(0), T[], T[], T[], zero(T), T(trust), false, 0,
    )
    isempty(cs) || restore_constraints!(run.X, cs, run.cws) ||
        throw(ArgumentError(@msg("geometry: the restore cannot move the starting geometry onto the $(length(cs)) constraints")))
    try
        _place_atoms!(tmol, run.X)
        E0, G0 = _saddle_evaluate(evaluator, tmol, n)
        _saddle_start!(run, E0, G0)
        if hessian === :exact
            _load_hessian!(run.H, _exact_hessian(hessian_evaluator, tmol))
        else
            model_hessian!(run.H, ModelHessianWorkspace{T}(n), tmol, Val(:lindh_simplified))
        end
    catch err
        err isa InterruptException && rethrow()
        throw(OptimizationStepError(OptimizationFailed(@msg("failed at step 1")), err))
    end
    state = OptimizationState{T}(run.X, run.E, run.Gp, 1, zero(T), zero(T))
    energies = T[]
    gnorms = T[]
    reason = :max_steps
    nneg = 0
    while true
        b, V, Z = try
            b, V, Z = _reduced_eigen!(run.rws, run.H, run.X, run.masses, run.cs)
            if length(run.gz) != length(b)
                run.pws, run.gz, run.hz, run.wz = _saddle_buffers(T, length(b))
            end
            _saddle_project!(run, Z)
            (b, V, Z)
        catch err
            err isa InterruptException && rethrow()
            throw(OptimizationStepError(OptimizationFailed(@msg("failed at step $(state.step + 1)")), err))
        end
        τ = _index_threshold(b)
        nneg = 0
        for x in b
            x < -τ && (nneg += 1)
        end
        p = _followed_mode!(run, b, V, Z, Int(mode), τ)
        state.E = run.E
        push!(energies, run.E)
        push!(gnorms, sqrt(sum(abs2, run.Gp)))
        _report(log, trajectory, tmol, state, gnorms[end])
        # The followed component of the gradient, formed as `prfo_step!` forms it.
        nz = length(b)
        for i in 1:nz
            f = zero(T)
            for j in 1:nz
                f += V[j, i] * run.gz[j]
            end
            run.wz[i] = f
        end
        kick = false
        if converged(options, state)
            nneg == 1 && (reason = :converged; break)
            # The index is judged only where the gradient itself has converged, not where only the energy
            # change is small. Only an exact Hessian has an index that can be wrong by the model: a followed
            # component within the gradient threshold of an index-zero point is climbed by the kick; every
            # other converged gradient without index one ends the search.
            if _gradient_met(options, state)
                kick = hessian === :exact && nneg == 0 && abs(run.wz[p]) <= options.grad_tol
                kick || (reason = :wrong_index; break)
            end
        end
        state.step > options.max_steps && break
        En = try
            steplen, predicted = _saddle_step!(run, b, V, Z, p, kick, τ, options.grad_tol)
            _place_atoms!(tmol, run.Xn)
            En, Gn = _saddle_evaluate(evaluator, tmol, n)
            _saddle_accept!(run, En, Gn, steplen, predicted)
            En
        catch err
            err isa InterruptException && rethrow()
            throw(OptimizationStepError(OptimizationFailed(@msg("failed at step $(state.step + 1)")), err))
        end
        state.ΔE = En - run.E
        dx = zero(T)
        for x in run.s
            dx = max(dx, abs(x))
        end
        state.dx_max = dx
        state.step += 1
        run.E = En
        copyto!(run.X, run.Xn)
    end
    return SaddleResult{T}(
        reason === :converged, reason, run.E, copy(run.X), state.step, run.evaluations, energies, gnorms,
        copy(run.H), nneg,
    )
end

"""
    lst_maximum(evaluator, reactant::Molecule, product::Molecule; npoints = 10) -> (mol, E, index)

The highest-energy interior point of the straight line of `npoints` geometries from `reactant` to
`product` ([`interpolate_images`](@ref), endpoints included, `npoints ≥ 3`) under `evaluator(mol) -> (E, G)`:
the molecule at that point, its energy and its index in the band (`2 ≤ index ≤ npoints − 1`; the
first of equal energies). The endpoints are not evaluated. Throws what [`interpolate_images`](@ref) throws and an `ArgumentError` for an energy that is not finite.
"""
function lst_maximum(evaluator, reactant::Molecule{T}, product::Molecule{T}; npoints::Integer = 10) where {T}
    images = interpolate_images(reactant, product, npoints)
    best = 0
    Ebest = typemin(T)
    for i in 2:(npoints - 1)
        E = T(evaluator(_with_positions(reactant, images[i]))[1])
        isfinite(E) || throw(ArgumentError(@msg("geometry: the evaluator returned the energy $(Float64(E)) at point $(i)")))
        if best == 0 || E > Ebest
            best = i
            Ebest = E
        end
    end
    return _with_positions(reactant, images[best]), Ebest, best
end
