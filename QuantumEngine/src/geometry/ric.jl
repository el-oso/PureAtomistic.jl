"""
    RICOptimizer{T}(; torsions = true, initial_inverse = (2.0, 5.0, 8.0), caps = (0.30, 0.50))

The quasi-Newton minimizer in redundant internal coordinates (Pulay and Fogarasi, J. Chem. Phys. 96,
2856 (1992); Bakken and Helgaker, J. Chem. Phys. 117, 9160 (2002)) that the oracle uses by default.
Each step maps the Cartesian gradient to the internals (`g_q = B⁺ᵀ g`), takes `dq = −H⁻¹ g_q` from a
BFGS inverse Hessian started at the diagonal `initial_inverse` (stretches, bends, torsions) and capped
at `caps[1]` for a stretch and `caps[2]` for a bend or torsion by scaling the whole step, transforms
`dq` back to Cartesians by [`back_transform!`](@ref) and backtracks along that direction until the
Armijo condition (`c₁ = 1e-4`, quadratic interpolation, a trial accepted below `α = 1e-4`) holds.
`torsions = false` gives the oracle's primitives.

`optimize` binds the optimizer to an evaluator and a molecule; only a bound optimizer steps. The
primitives are those of the starting geometry. When a step starts at a geometry that gives another
list (a bond forms or breaks, a bend enters or leaves its window), `step!` returns
`:topology_changed` and changes nothing; `optimize` then rebuilds the internals and restarts the
inverse Hessian at the diagonal. Throws an `ArgumentError` for a nonpositive entry of
`initial_inverse` or `caps`.
"""
mutable struct RICOptimizer{T <: AbstractFloat, F} <: AbstractOptimizer
    const torsions::Bool
    const initial_inverse::NTuple{3, T}
    const caps::NTuple{2, T}
    const options::OptimizationOptions{T}
    const evaluator::F
    const mol::Molecule{T, Vector{Atom{T}}}
    const Z::Vector{Int}
    const ri::RedundantInternals{T}
    const Hinv::Matrix{T}
    const sink::_CompareSink
    const nbr::Matrix{Int}
    const cnt::Vector{Int}
    const g::Vector{T}
    const p::Vector{T}
    const Xn::Matrix{T}
    const Xt::Matrix{T}
    const gq::Vector{T}
    const gq0::Vector{T}
    const q0::Vector{T}
    const dq::Vector{T}
    const v::Vector{T}
    const s::Vector{T}
    const y::Vector{T}
    evaluations::Int
    valid::Bool
end

function RICOptimizer{T}(;
        torsions::Bool = true, initial_inverse = (2.0, 5.0, 8.0), caps = (0.30, 0.50),
    ) where {T <: AbstractFloat}
    length(initial_inverse) == 3 && all(>(0), initial_inverse) ||
        throw(ArgumentError(@msg("geometry: initial_inverse must be three positive numbers, got $(string(initial_inverse))")))
    length(caps) == 2 && all(>(0), caps) ||
        throw(ArgumentError(@msg("geometry: caps must be two positive numbers, got $(string(caps))")))
    return _ric(
        T, nothing, Molecule(Atom{T}[]), RedundantInternals{T}(Primitive[], 0), torsions,
        NTuple{3, T}(initial_inverse), NTuple{2, T}(caps), OptimizationOptions{T}(),
    )
end

RICOptimizer(; kw...) = RICOptimizer{Float64}(; kw...)

# The optimizer over the internals `ri` of `mol`, with every work array allocated.
function _ric(::Type{T}, evaluator, mol::Molecule{T, Vector{Atom{T}}}, ri::RedundantInternals{T}, torsions, inv0, caps, options) where {T}
    n = ri.natom
    nq = length(ri.primitives)
    Hinv = zeros(T, nq, nq)
    for (m, p) in enumerate(ri.primitives)
        Hinv[m, m] = inv0[p.kind === Stretch ? 1 : p.kind === Bend ? 2 : 3]
    end
    Z = Int[basis_element(a) for a in mol.atoms]
    return RICOptimizer{T, typeof(evaluator)}(
        torsions, inv0, caps, options, evaluator, mol, Z, ri, Hinv,
        _CompareSink(ri.primitives, 0, true), zeros(Int, n, n), zeros(Int, n),
        zeros(T, 3n), zeros(T, 3n), zeros(T, 3, n), zeros(T, 3, n),
        zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq),
        0, false,
    )
end

# The bytes `_ric` allocates beyond the internals: `Hinv` (`nq²`), seven vectors of length `nq`, four
# arrays of `3n` entries (`g`, `p`, `Xn`, `Xt`), `nbr` (`n²` integers), `cnt` and `Z`.
_ric_bytes(::Type{T}, nq::Int, n::Int) where {T} = sizeof(T) * (nq^2 + 7nq + 12n) + sizeof(Int) * (n^2 + 2n)

_bind(opt::AbstractOptimizer, evaluator, mol::Molecule, options, memory_limit_bytes::Int) =
    throw(ArgumentError(@msg("geometry: optimize does not support a $(nameof(typeof(opt)))")))

# The optimizer `opt` bound to `evaluator` and `mol`, with the internals of `mol`.
function _bind(opt::RICOptimizer{T}, evaluator, mol::Molecule, options::OptimizationOptions{T}, memory_limit_bytes::Int) where {T}
    atoms = Vector{Atom{T}}(undef, length(mol.atoms))
    for (c, i) in enumerate(eachindex(mol.atoms))
        atoms[c] = mol.atoms[i]
    end
    template = Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = mol.point_charges)
    ri = internals(template; torsions = opt.torsions, memory_limit_bytes)
    _check_memory("optimize", _internals_bytes(T, length(ri.primitives), ri.natom) + _ric_bytes(T, length(ri.primitives), ri.natom), memory_limit_bytes)
    return _ric(T, evaluator, template, ri, opt.torsions, opt.initial_inverse, opt.caps, options)
end

# The optimizer `opt` with internals rebuilt at the geometry `X` and the inverse Hessian restarted; the
# evaluations made so far are kept.
function _rebuild(opt::RICOptimizer{T}, X::Matrix{T}, memory_limit_bytes::Int) where {T}
    _set_atoms!(opt, X)
    ri = internals(opt.mol; torsions = opt.torsions, memory_limit_bytes)
    _check_memory("optimize", _internals_bytes(T, length(ri.primitives), ri.natom) + _ric_bytes(T, length(ri.primitives), ri.natom), memory_limit_bytes)
    rebuilt = _ric(T, opt.evaluator, opt.mol, ri, opt.torsions, opt.initial_inverse, opt.caps, opt.options)
    rebuilt.evaluations = opt.evaluations
    return rebuilt
end

# The atoms of the bound molecule moved to the positions `X` (`3 × natom`, bohr).
function _set_atoms!(opt::RICOptimizer{T}, X::Matrix{T}) where {T}
    atoms = opt.mol.atoms
    for a in eachindex(atoms)
        p = atoms[a]
        atoms[a] = Atom{T}(p.Z, p.symbol, SVector{3, T}(X[1, a], X[2, a], X[3, a]), p.ghost, p.mass)
    end
    return nothing
end

# The energy and gradient of the evaluator at `X`. Throws an `ArgumentError` for a non-finite energy
# and a `DimensionMismatch` for a gradient that is not `3 × natom`.
function _evaluate!(opt::RICOptimizer{T}, X::Matrix{T}) where {T}
    _set_atoms!(opt, X)
    res = opt.evaluator(opt.mol)
    opt.evaluations += 1
    E = T(res[1])
    G = res[2]::AbstractMatrix
    isfinite(E) || throw(ArgumentError(@msg("geometry: the evaluator returned the energy $(Float64(E))")))
    size(G) == size(X) ||
        throw(DimensionMismatch(@msg("geometry: the evaluator's gradient must be 3 × $(size(X, 2)), got $(size(G, 1)) × $(size(G, 2))")))
    return E, G
end

converged(opt::RICOptimizer, state::OptimizationState) = converged(opt.options, state)

function _step!(::RICOptimizer{T, Nothing}, ::OptimizationState{T}) where {T}
    throw(ArgumentError(@msg("geometry: this RICOptimizer is not bound to an evaluator; pass it to optimize")))
end

# The largest ratio of a step in a primitive to its cap, or zero when none exceeds its cap.
function _cap_ratio(opt::RICOptimizer{T}) where {T}
    ratio = zero(T)
    for (m, p) in enumerate(opt.ri.primitives)
        cap = p.kind === Stretch ? opt.caps[1] : opt.caps[2]
        a = abs(opt.dq[m])
        a > cap && (ratio = max(ratio, a / cap))
    end
    return ratio
end

# The primitives, B-matrix and pseudo-inverses of `opt.ri` at `X`.
function _refresh!(opt::RICOptimizer{T}, X::Matrix{T}) where {T}
    primitive_values!(opt.ri.q, opt.ri, X)
    bmatrix!(opt.ri, X)
    ginverse!(opt.ri)
    return nothing
end

# The BFGS update of the inverse internal Hessian by the step `s` and gradient change `y`, skipped
# unless `sᵀy > 1e-8`.
function _bfgs_update!(Hinv::Matrix{T}, v::Vector{T}, s::Vector{T}, y::Vector{T}) where {T}
    ys = zero(T)
    for m in eachindex(s)
        ys += s[m] * y[m]
    end
    ys > T(1.0e-8) || return nothing
    mul!(v, Hinv, y)
    yv = zero(T)
    for m in eachindex(y)
        yv += y[m] * v[m]
    end
    ρ = inv(ys)
    c = ρ + ρ^2 * yv
    for j in axes(Hinv, 2), i in axes(Hinv, 1)
        Hinv[i, j] += c * s[i] * s[j] - ρ * (s[i] * v[j] + v[i] * s[j])
    end
    return nothing
end

"""
    step!(opt::RICOptimizer, state::OptimizationState) -> Symbol

One step of a bound [`RICOptimizer`](@ref): returns `:stepped` after moving `state` to the accepted
point (its geometry, energy, gradient, `ΔE`, `dx_max` and `step`), or `:topology_changed` when the
geometry of `state` gives other primitives than the optimizer holds, with `state` unchanged. The
evaluator is called once per trial of the line search, and its errors propagate. `state` must be the
point the optimizer last accepted (or, for a new optimizer, the point it was bound at): its
internals are reused from that point. The Cartesian back-transformation is not required to converge,
as in the oracle; the line search guards the step. Throws an
`ArgumentError` for an optimizer not bound by `optimize` and a `DimensionMismatch` for a `state` of
another size.
"""
step!(opt::RICOptimizer, state::OptimizationState) = _step!(opt, state)

function _step!(opt::RICOptimizer{T}, state::OptimizationState{T}) where {T}
    ri = opt.ri
    n = ri.natom
    X = state.X
    size(X) == (3, n) ||
        throw(DimensionMismatch(@msg("geometry: the state must be 3 × $(n) for $(n) atoms, got $(size(X, 1)) × $(size(X, 2))")))
    _same_primitives!(opt.sink, X, opt.Z, opt.torsions, opt.nbr, opt.cnt) || return :topology_changed
    opt.valid || _refresh!(opt, X)
    nq = length(ri.primitives)
    for a in 1:n, k in 1:3
        opt.g[3 * (a - 1) + k] = state.G[k, a]
    end
    mul!(opt.gq, ri.Binv', opt.g)
    copyto!(opt.gq0, opt.gq)
    copyto!(opt.q0, ri.q)
    mul!(opt.dq, opt.Hinv, opt.gq)
    for m in 1:nq
        opt.dq[m] = -opt.dq[m]
    end
    ratio = _cap_ratio(opt)
    if ratio > 0
        for m in 1:nq
            opt.dq[m] /= ratio
        end
    end
    copyto!(opt.Xn, X)
    back_transform!(opt.Xn, ri, opt.dq)
    dot_gp = zero(T)
    for a in 1:n, k in 1:3
        opt.p[3 * (a - 1) + k] = opt.Xn[k, a] - X[k, a]
        dot_gp += opt.g[3 * (a - 1) + k] * opt.p[3 * (a - 1) + k]
    end
    # Armijo backtracking along the Cartesian direction.
    E0 = state.E
    α = one(T)
    local E::T
    local G::AbstractMatrix
    while true
        for a in 1:n, k in 1:3
            opt.Xt[k, a] = X[k, a] + α * opt.p[3 * (a - 1) + k]
        end
        E, G = _evaluate!(opt, opt.Xt)
        (E <= E0 + T(1.0e-4) * α * dot_gp || α < T(1.0e-4)) && break
        denom = 2 * (E - E0 - α * dot_gp)
        if abs(denom) > T(1.0e-12)
            α = clamp(-dot_gp * α^2 / denom, T(0.1) * α, T(0.5) * α)
        else
            α *= T(0.5)
        end
    end
    dx_max = zero(T)
    for m in eachindex(opt.p)
        dx_max = max(dx_max, abs(α * opt.p[m]))
    end
    copyto!(X, opt.Xt)
    copyto!(state.G, G)
    state.ΔE = E - E0
    state.E = E
    state.dx_max = dx_max
    state.step += 1
    # Update the inverse Hessian with the step and gradient change in the internals.
    _refresh!(opt, X)
    opt.valid = true
    for a in 1:n, k in 1:3
        opt.g[3 * (a - 1) + k] = G[k, a]
    end
    mul!(opt.gq, ri.Binv', opt.g)
    for (m, p) in enumerate(ri.primitives)
        opt.s[m] = _difference(p, ri.q[m], opt.q0[m])
        opt.y[m] = opt.gq[m] - opt.gq0[m]
    end
    _bfgs_update!(opt.Hinv, opt.v, opt.s, opt.y)
    return :stepped
end

"""
    OptimizationStepError(failure, cause)

The error that stops a run of [`optimize`](@ref): `failure` is the `OptimizationFailed` that names the
step (`failed at step n`) and `cause` is the error raised while taking it, kept as it is.
"""
struct OptimizationStepError <: Exception
    failure::OptimizationFailed
    cause::Exception
end

"""
    optimize(evaluator, mol::Molecule; optimizer = RICOptimizer{T}(), constraints = (),
             options = OptimizationOptions{T}(), log = nothing, trajectory = nothing,
             memory_limit_bytes = 2^31) -> OptimizationResult

Minimize the energy of `mol` by `optimizer`, driven by `evaluator(mol) -> (E, G)` with `G` the
`3 × natom` gradient (Ha/bohr) of the energy `E` (Ha). `optimize` owns the evaluations, the test
[`converged`](@ref) with `options` (checked at every point, the last included) and at most
`options.max_steps` steps beyond the first evaluation. With `log` an `IO`, it writes one
[`write_opt_line`](@ref) per step (the first evaluation is step 1), the energy and the Euclidean norm
of the gradient, and with `trajectory` an `IO` one [`write_trajectory_frame`](@ref) per step. When a step
reports `:topology_changed` the internals are rebuilt and the inverse Hessian restarted.

The evaluator is called on one molecule whose atoms are moved in place between calls.

The result holds the last point, with `steps` the number of points (log lines), `evaluations` the
number of evaluator calls (more than `steps` when the line search backtracks), and `energies` and
`gnorms` at each step; it has `converged = false` and `reason = :max_steps` when the steps ran out.
An error raised while taking a step (the evaluator's among them) stops the run as an
[`OptimizationStepError`](@ref) holding an `OptimizationFailed` that names the step and the error
itself; nothing is retried.
Throws an `ArgumentError` for a non-empty `constraints` (the constrained step is not available here)
and for internals that exceed `memory_limit_bytes`.
"""
function optimize(
        evaluator, mol::Molecule{T}; optimizer::AbstractOptimizer = RICOptimizer{T}(), constraints = (),
        options::OptimizationOptions{T} = OptimizationOptions{T}(), log::Union{Nothing, Base.IO} = nothing,
        trajectory::Union{Nothing, Base.IO} = nothing, memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat}
    isempty(constraints) ||
        throw(ArgumentError(@msg("geometry: optimize has no constrained step: $(length(constraints)) constraints were given")))
    bound = _bind(optimizer, evaluator, mol, options, memory_limit_bytes)
    X = _coordinates(bound.mol)
    E, G = try
        _evaluate!(bound, X)
    catch err
        err isa InterruptException && rethrow()
        throw(OptimizationStepError(OptimizationFailed(@msg("failed at step 1")), err))
    end
    state = OptimizationState(X, E, Matrix{T}(G))
    energies = T[E]
    gnorms = T[sqrt(sum(abs2, state.G))]
    reason = :max_steps
    _report(log, trajectory, bound.mol, state, gnorms[end])
    while true
        if converged(bound, state)
            reason = :converged
            break
        end
        state.step > options.max_steps && break
        r = try
            step!(bound, state)
        catch err
            err isa InterruptException && rethrow()
            throw(OptimizationStepError(OptimizationFailed(@msg("failed at step $(state.step + 1)")), err))
        end
        if r === :topology_changed
            bound = _rebuild(bound, state.X, memory_limit_bytes)
            r = try
                step!(bound, state)
            catch err
                err isa InterruptException && rethrow()
                throw(OptimizationStepError(OptimizationFailed(@msg("failed at step $(state.step + 1)")), err))
            end
            r === :stepped ||
                throw(
                    OptimizationStepError(
                        OptimizationFailed(@msg("failed at step $(state.step + 1)")),
                        ErrorException(@msg("geometry: the primitives changed again right after a rebuild")),
                    )
                )
        end
        push!(energies, state.E)
        push!(gnorms, sqrt(sum(abs2, state.G)))
        _report(log, trajectory, bound.mol, state, gnorms[end])
    end
    return OptimizationResult{T}(reason === :converged, reason, state.E, copy(state.X), state.step, bound.evaluations, energies, gnorms)
end

_report(::Nothing, ::Nothing, mol, state, gnorm) = nothing
function _report(log, trajectory, mol, state, gnorm)
    isnothing(log) || write_opt_line(log, state.step, state.E, gnorm)
    isnothing(trajectory) || write_trajectory_frame(trajectory, mol, state.X, state.E)
    return nothing
end
