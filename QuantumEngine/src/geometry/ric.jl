"""
    RICOptimizer{T}(; torsions = true, initial_inverse = (2.0, 5.0, 8.0), caps = (0.30, 0.50),
                    rigid_weight = 0.01)

The quasi-Newton minimizer in redundant internal coordinates (Pulay and Fogarasi, J. Chem. Phys. 96,
2856 (1992); Bakken and Helgaker, J. Chem. Phys. 117, 9160 (2002)) that the oracle uses by default.
Each step maps the Cartesian gradient to the internals (`g_q = B⁺ᵀ g`), takes `dq = −H⁻¹ g_q` from a
BFGS inverse Hessian started at the diagonal `initial_inverse` (stretches, bends, torsions) and capped
at `caps[1]` for a stretch and `caps[2]` for a bend or torsion by scaling the whole step, transforms
`dq` back to Cartesians by [`back_transform!`](@ref) and backtracks along that direction until the
Armijo condition (`c₁ = 1e-4`, quadratic interpolation, a trial accepted below `α = 1e-4`) holds.
`torsions = false` gives the oracle's primitives.

With constraints (`optimize(...; constraints)`), the gradient that the convergence test sees is
projected off the constraint rows at every evaluation, the step is the
[`constrained_step!`](@ref) of `½ dᵀ H d + g_qᵀ d` subject to `C d = −r`, with `H = P H_q P + h (I − P)`
(`H_q` the inverse of the BFGS inverse Hessian, `P = B B⁺`, `h` the smallest diagonal entry of `H_q`)
and `C = B_c B⁺`, and every trial point
of the line search is moved onto the constraints by [`restore_constraints!`](@ref). An internal step
moves no atom rigidly, so when a frozen atom is among the constraints the step gains the six rigid
motions of the molecule (translations and rotations about the centroid) as unknowns, with zero
gradient and the Hessian `rigid_weight h`; the converged
geometry does not depend on that weight.

`optimize` binds the optimizer to an evaluator and a molecule; only a bound optimizer steps. The
primitives are those of the starting geometry. When a step starts at a geometry that gives another
list (a bond forms or breaks, a bend enters or leaves its window), `step!` returns
`:topology_changed` and changes nothing; `optimize` then rebuilds the internals and restarts the
inverse Hessian at the diagonal. Throws an `ArgumentError` for a nonpositive entry of
`initial_inverse` or `caps` and for a nonpositive `rigid_weight`.
"""
mutable struct RICOptimizer{T <: AbstractFloat, F} <: AbstractOptimizer
    const torsions::Bool
    const initial_inverse::NTuple{3, T}
    const caps::NTuple{2, T}
    const rigid_weight::T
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
    const Gp::Matrix{T}
    const cs::Vector{Constraint{T}}
    const cws::ConstraintWorkspace{T}
    const qws::ConstrainedStepWorkspace{T}
    const Hq::Matrix{T}
    const Pq::Matrix{T}
    const Hx::Matrix{T}
    const Cx::Matrix{T}
    const CB::Matrix{T}
    const CR::Matrix{T}
    const R::Matrix{T}
    const z::Vector{T}
    const gz::Vector{T}
    evaluations::Int
    valid::Bool
end

function RICOptimizer{T}(;
        torsions::Bool = true, initial_inverse = (2.0, 5.0, 8.0), caps = (0.3, 0.5), rigid_weight::Real = 0.01,
    ) where {T <: AbstractFloat}
    length(initial_inverse) == 3 && all(>(0), initial_inverse) ||
        throw(ArgumentError(@msg("geometry: initial_inverse must be three positive numbers, got $(string(initial_inverse))")))
    length(caps) == 2 && all(>(0), caps) ||
        throw(ArgumentError(@msg("geometry: caps must be two positive numbers, got $(string(caps))")))
    rigid_weight > 0 || throw(ArgumentError(@msg("geometry: rigid_weight must be positive, got $(Float64(rigid_weight))")))
    return _ric(
        T, nothing, Molecule(Atom{T}[]), RedundantInternals{T}(Primitive[], 0), torsions,
        NTuple{3, T}(initial_inverse), NTuple{2, T}(caps), T(rigid_weight), OptimizationOptions{T}(), Constraint{T}[], 2^31,
    )
end

RICOptimizer(; kw...) = RICOptimizer{Float64}(; kw...)

# The number of rigid motions the constrained step adds: six when a frozen atom is among `cs`.
_rigid_count(cs::Vector{<:Constraint}) = any(c -> c.kind === FreezeAtom, cs) ? 6 : 0

# The optimizer over the internals `ri` of `mol` with the constraints `cs`, with every work array
# allocated; the arrays of the constrained step are empty without constraints.
function _ric(::Type{T}, evaluator, mol::Molecule{T, Vector{Atom{T}}}, ri::RedundantInternals{T}, torsions, inv0, caps, rigid_weight, options, cs::Vector{Constraint{T}}, memory_limit_bytes::Int) where {T}
    n = ri.natom
    nq = length(ri.primitives)
    Hinv = zeros(T, nq, nq)
    for (m, p) in enumerate(ri.primitives)
        Hinv[m, m] = inv0[p.kind === Stretch ? 1 : p.kind === Bend ? 2 : 3]
    end
    Z = Int[basis_element(a) for a in mol.atoms]
    m = _row_count(cs)
    nr = _rigid_count(cs)
    nqc = isempty(cs) ? 0 : nq
    nz = isempty(cs) ? 0 : nq + nr
    return RICOptimizer{T, typeof(evaluator)}(
        torsions, inv0, caps, rigid_weight, options, evaluator, mol, Z, ri, Hinv,
        _CompareSink(ri.primitives, 0, true), zeros(Int, n, n), zeros(Int, n),
        zeros(T, 3n), zeros(T, 3n), zeros(T, 3, n), zeros(T, 3, n),
        zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq), zeros(T, nq),
        zeros(T, 3, n), cs, ConstraintWorkspace{T}(isempty(cs) ? 0 : n, m; memory_limit_bytes),
        ConstrainedStepWorkspace{T}(nz, m; memory_limit_bytes), zeros(T, nqc, nqc), zeros(T, nqc, nqc), zeros(T, nz, nz),
        zeros(T, m, nz), zeros(T, m, nqc), zeros(T, m, nr), zeros(T, 3n, nr), zeros(T, nz), zeros(T, nz),
        0, false,
    )
end

# The bytes `_ric` allocates beyond the internals and the constrained step: `Hinv` (`nq²`), seven
# vectors of length `nq`, five arrays of `3n` entries (`g`, `p`, `Xn`, `Xt`, `Gp`), `nbr` (`n²`
# integers), `cnt` and `Z`.
_ric_bytes(::Type{T}, nq::Int, n::Int) where {T} = sizeof(T) * (nq^2 + 7nq + 15n) + sizeof(Int) * (n^2 + 2n)

# The bytes of the constrained step of `_ric` for `m` constraint rows and `nr` rigid motions over `nq`
# primitives and `n` atoms: its two workspaces and `Hq`, `Pq`, `Hx`, `Cx`, `CB`, `CR`, `R`, `z` and `gz`.
function _ric_constrained_bytes(::Type{T}, nq::Int, n::Int, m::Int, nr::Int) where {T}
    iszero(m) && return 0
    nz = nq + nr
    return _constraint_bytes(T, n, m) + _step_bytes(T, nz, m) +
        sizeof(T) * (2nq^2 + nz^2 + m * nz + m * nq + m * nr + 3n * nr + 2nz)
end

_ric_total_bytes(::Type{T}, ri::RedundantInternals, cs::Vector{<:Constraint}) where {T} =
    _internals_bytes(T, length(ri.primitives), ri.natom) + _ric_bytes(T, length(ri.primitives), ri.natom) +
    _ric_constrained_bytes(T, length(ri.primitives), ri.natom, _row_count(cs), _rigid_count(cs))

_bind(opt::AbstractOptimizer, evaluator, mol::Molecule, options, memory_limit_bytes::Int, cs = nothing) =
    throw(ArgumentError(@msg("geometry: optimize does not support a $(nameof(typeof(opt)))")))

# Throws unless every atom a constraint names is an atom of a molecule of `n` atoms.
function _check_constraint_atoms(cs::Vector{<:Constraint}, n::Int)
    for c in cs, s in 1:_atom_count(c.kind)
        a = c.atoms[s]
        1 <= a <= n || throw(ArgumentError(@msg("geometry: constraint atom $(a) is outside the molecule of $(n) atoms")))
    end
    return nothing
end

# A copy of `mol` whose atoms are a `Vector`, read through the axes of its atoms: the molecule a bound
# optimizer moves in place.
function _template(mol::Molecule{T}) where {T}
    atoms = Vector{Atom{T}}(undef, length(mol.atoms))
    for (c, i) in enumerate(eachindex(mol.atoms))
        atoms[c] = mol.atoms[i]
    end
    return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity, point_charges = mol.point_charges)
end

# The optimizer `opt` bound to `evaluator` and `mol` with the constraints `cs`, with the internals of
# `mol`.
function _bind(opt::RICOptimizer{T}, evaluator, mol::Molecule, options::OptimizationOptions{T}, memory_limit_bytes::Int, cs::Vector{Constraint{T}} = Constraint{T}[]) where {T}
    template = _template(mol)
    _check_constraint_atoms(cs, length(template.atoms))
    ri = internals(template; torsions = opt.torsions, memory_limit_bytes)
    _check_memory("optimize", _ric_total_bytes(T, ri, cs), memory_limit_bytes)
    return _ric(T, evaluator, template, ri, opt.torsions, opt.initial_inverse, opt.caps, opt.rigid_weight, options, cs, memory_limit_bytes)
end

# The optimizer `opt` with internals rebuilt at the geometry `X` and the inverse Hessian restarted; the
# evaluations made so far are kept.
function _rebuild(opt::RICOptimizer{T}, X::Matrix{T}, memory_limit_bytes::Int) where {T}
    _set_atoms!(opt, X)
    ri = internals(opt.mol; torsions = opt.torsions, memory_limit_bytes)
    _check_memory("optimize", _ric_total_bytes(T, ri, opt.cs), memory_limit_bytes)
    rebuilt = _ric(T, opt.evaluator, opt.mol, ri, opt.torsions, opt.initial_inverse, opt.caps, opt.rigid_weight, opt.options, opt.cs, memory_limit_bytes)
    rebuilt.evaluations = opt.evaluations
    # A constrained step reads the full gradient of the last evaluation from `g`.
    copyto!(rebuilt.g, opt.g)
    return rebuilt
end

# The atoms of the molecule bound into the optimizer `opt` moved to the positions `X` (`3 × natom`, bohr).
function _set_atoms!(opt::AbstractOptimizer, X::Matrix{T}) where {T}
    atoms = opt.mol.atoms
    for a in eachindex(atoms)
        p = atoms[a]
        atoms[a] = Atom{T}(p.Z, p.symbol, SVector{3, T}(X[1, a], X[2, a], X[3, a]), p.ghost, p.mass)
    end
    return nothing
end

# The energy and gradient of the evaluator bound into `opt` at `X`. Throws an `ArgumentError` for a non-finite energy
# and a `DimensionMismatch` for a gradient that is not `3 × natom`.
function _evaluate!(opt::AbstractOptimizer, X::Matrix{T}) where {T}
    _set_atoms!(opt, X)
    res = opt.evaluator(opt.mol)
    opt.evaluations += 1
    E = T(res[1])
    G = res[2]::AbstractMatrix
    isfinite(E) || throw(ArgumentError(@msg("geometry: the evaluator returned the energy $(Float64(E))")))
    size(G) == size(X) ||
        throw(DimensionMismatch(@msg("geometry: the evaluator's gradient must be 3 × $(size(X, 2)), got $(size(G, 1)) × $(size(G, 2))")))
    copyto!(opt.Gp, G)
    # With constraints the internal gradient comes from the full gradient, kept in `opt.g`; the
    # projected gradient is the one the convergence criteria see.
    if !isempty(opt.cs)
        for a in axes(opt.Gp, 2), k in 1:3
            opt.g[3 * (a - 1) + k] = opt.Gp[k, a]
        end
        _project_gradient!(opt.Gp, opt.cs, opt.cws, X)
    end
    return E, opt.Gp
end

# The rigid motions of the geometry `X` into the columns of `R` (`3n × 6`): the three translations
# and the rotations about the axes through the centroid, `ω × (x − centroid)`.
function _rigid_motions!(R::Matrix{T}, X::Matrix{T}) where {T}
    n = size(X, 2)
    fill!(R, zero(T))
    cx, cy, cz = zero(T), zero(T), zero(T)
    for a in 1:n
        cx += X[1, a]
        cy += X[2, a]
        cz += X[3, a]
    end
    cx, cy, cz = cx / n, cy / n, cz / n
    for a in 1:n
        o = 3 * (a - 1)
        dx, dy, dz = X[1, a] - cx, X[2, a] - cy, X[3, a] - cz
        R[o + 1, 1] = one(T)
        R[o + 2, 2] = one(T)
        R[o + 3, 3] = one(T)
        R[o + 2, 4], R[o + 3, 4] = -dz, dy
        R[o + 1, 5], R[o + 3, 5] = dz, -dx
        R[o + 1, 6], R[o + 2, 6] = -dy, dx
    end
    return R
end

# `B = A⁻¹` for a symmetric positive definite `A` by its Cholesky factorization: the internal Hessian
# from the inverse Hessian, which the BFGS update keeps positive definite, and the Cartesian inverse
# model Hessian.
function _spd_inverse!(B::Matrix{T}, A::Matrix{T}, what::String) where {T}
    copyto!(B, A)
    info = potrf!('U', B)[2]
    iszero(info) ||
        throw(ArgumentError(@msg("geometry: $(what) is not positive definite (leading minor $(info))")))
    potri!('U', B)
    for j in axes(B, 2), i in (j + 1):size(B, 1)
        B[i, j] = B[j, i]
    end
    return B
end

# The internal step `opt.dq` (and the rigid motions in `opt.z[nq+1:end]`) of the QP of the constraints
# at `X`, from the internal gradient `opt.gq`.
function _constrained_internal_step!(opt::RICOptimizer{T}, X::Matrix{T}) where {T}
    ri = opt.ri
    nq = length(ri.primitives)
    nr = size(opt.R, 2)
    cws = opt.cws
    constraint_rows!(cws.Bc, cws.r, opt.cs, X)
    _spd_inverse!(opt.Hq, opt.Hinv, "the inverse Hessian")
    mul!(opt.CB, cws.Bc, ri.Binv)
    hmin = typemax(T)
    for j in 1:nq
        hmin = min(hmin, opt.Hq[j, j])
    end
    # The redundant internals move only within the range of `B`: the Hessian of the QP is
    # `P Hq P + hmin (I − P)` with the projector `P = B Binv`, so the step has no component that the
    # Cartesian back-transformation would discard. The gradient and the constraint rows lie in that
    # range already.
    mul!(opt.Pq, ri.B, ri.Binv)
    top = view(opt.Hx, 1:nq, 1:nq)
    mul!(top, opt.Hq, opt.Pq)
    mul!(opt.Hq, opt.Pq, top)
    fill!(opt.Hx, zero(T))
    for j in 1:nq
        for i in 1:nq
            opt.Hx[i, j] = opt.Hq[i, j] - hmin * opt.Pq[i, j]
        end
        opt.Hx[j, j] += hmin
        opt.gz[j] = opt.gq[j]
        for i in axes(opt.Cx, 1)
            opt.Cx[i, j] = opt.CB[i, j]
        end
    end
    if nr > 0
        _rigid_motions!(opt.R, X)
        mul!(opt.CR, cws.Bc, opt.R)
        μ = opt.rigid_weight * hmin
        for j in 1:nr
            opt.Hx[nq + j, nq + j] = μ
            opt.gz[nq + j] = zero(T)
            for i in axes(opt.Cx, 1)
                opt.Cx[i, nq + j] = opt.CR[i, j]
            end
        end
    end
    constrained_step!(opt.z, opt.qws, opt.Hx, opt.gz, opt.Cx, cws.r)
    for m in 1:nq
        opt.dq[m] = opt.z[m]
    end
    return nothing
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

# The BFGS update of the inverse Hessian `Hinv` by the step `s` and gradient change `y`, skipped
# unless `sᵀy > threshold` (1e-8 in the oracle's `ric_bfgs.rs`, 1e-10 in its `bfgs.rs`).
function _bfgs_update!(Hinv::Matrix{T}, v::Vector{T}, s::Vector{T}, y::Vector{T}, threshold::T) where {T}
    ys = zero(T)
    for m in eachindex(s)
        ys += s[m] * y[m]
    end
    ys > threshold || return nothing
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

# Armijo backtracking from `X` along the Cartesian direction `opt.p` with the gradient `opt.g`, as the
# oracle's `line_search.rs`: `c₁ = 1e-4`, each new trial at the minimum of the quadratic through the
# last one clamped to `[0.1α, 0.5α]`, and a trial accepted once `α < 1e-4`. With constraints each trial
# point is first moved onto them, and a restore that does not converge leaves a residual the next step
# removes. Returns the energy, the gradient and `α` of the accepted trial, whose geometry is `opt.Xt`.
function _line_search!(opt::AbstractOptimizer, X::Matrix{T}, E0::T) where {T}
    n = size(X, 2)
    constrained = !isempty(opt.cs)
    dot_gp = zero(T)
    for i in eachindex(opt.g, opt.p)
        dot_gp += opt.g[i] * opt.p[i]
    end
    α = one(T)
    while true
        for a in 1:n, k in 1:3
            opt.Xt[k, a] = X[k, a] + α * opt.p[3 * (a - 1) + k]
        end
        constrained && restore_constraints!(opt.Xt, opt.cs, opt.cws)
        E, G = _evaluate!(opt, opt.Xt)
        (E <= E0 + T(1.0e-4) * α * dot_gp || α < T(1.0e-4)) && return E, G, α
        denom = 2 * (E - E0 - α * dot_gp)
        if abs(denom) > T(1.0e-12)
            α = clamp(-dot_gp * α^2 / denom, T(0.1) * α, T(0.5) * α)
        else
            α *= T(0.5)
        end
    end
    return
end

# Move `state` to the accepted trial `opt.Xt` of the line search, with its energy `E` and gradient `G`.
function _accept!(state::OptimizationState{T}, opt::AbstractOptimizer, E::T, G::Matrix{T}, α::T) where {T}
    X = state.X
    constrained = !isempty(opt.cs)
    dx_max = zero(T)
    for m in eachindex(opt.p)
        dx_max = max(dx_max, abs(constrained ? opt.Xt[m] - X[m] : α * opt.p[m]))
    end
    copyto!(X, opt.Xt)
    copyto!(state.G, G)
    state.ΔE = E - state.E
    state.E = E
    state.dx_max = dx_max
    state.step += 1
    return nothing
end

"""
    step!(opt::RICOptimizer, state::OptimizationState) -> Symbol

One step of a bound [`RICOptimizer`](@ref): returns `:stepped` after moving `state` to the accepted
point (its geometry, energy, gradient, `ΔE`, `dx_max` and `step`), or `:topology_changed` when the
geometry of `state` gives other primitives than the optimizer holds, with `state` unchanged. The
evaluator is called once per trial of the line search, and its errors propagate. `state` must be the
point the optimizer last accepted (or, for a new optimizer, the point it was bound at): its
internals are reused from that point. With constraints, `state.G` is the projected gradient and the
full gradient is the one of the optimizer's last evaluation, which is that point's. The Cartesian
back-transformation is not required to converge, as in the oracle; the line search guards the step.
Throws an `ArgumentError` for an optimizer not bound by `optimize` and a `DimensionMismatch` for a
`state` of another size.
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
    constrained = !isempty(opt.cs)
    if !constrained
        for a in 1:n, k in 1:3
            opt.g[3 * (a - 1) + k] = state.G[k, a]
        end
    end
    mul!(opt.gq, ri.Binv', opt.g)
    copyto!(opt.gq0, opt.gq)
    copyto!(opt.q0, ri.q)
    if constrained
        _constrained_internal_step!(opt, X)
    else
        mul!(opt.dq, opt.Hinv, opt.gq)
        for m in 1:nq
            opt.dq[m] = -opt.dq[m]
        end
    end
    ratio = _cap_ratio(opt)
    if ratio > 0
        for m in 1:nq
            opt.dq[m] /= ratio
        end
        for j in (nq + 1):length(opt.z)
            opt.z[j] /= ratio
        end
    end
    copyto!(opt.Xn, X)
    # A constrained step is back-transformed to a thousandth of its length (at least `100 eps`): the rigid motions added
    # below assume the internal step happened, and the restore would undo them for a smaller step
    # that the fixed tolerance leaves in place.
    if constrained
        dqn = sqrt(sum(abs2, opt.dq))
        back_transform!(opt.Xn, ri, opt.dq; tol = max(min(T(1.0e-6), T(1.0e-3) * dqn), 100 * eps(T)))
    else
        back_transform!(opt.Xn, ri, opt.dq)
    end
    # The rigid motions of the step, about the centroid of the geometry the step starts from.
    for j in 1:size(opt.R, 2), a in 1:n, k in 1:3
        opt.Xn[k, a] += opt.R[3 * (a - 1) + k, j] * opt.z[nq + j]
    end
    for a in 1:n, k in 1:3
        opt.p[3 * (a - 1) + k] = opt.Xn[k, a] - X[k, a]
    end
    E, G, α = _line_search!(opt, X, state.E)
    _accept!(state, opt, E, G, α)
    # Update the inverse Hessian with the step and gradient change in the internals.
    _refresh!(opt, X)
    opt.valid = true
    if !constrained
        for a in 1:n, k in 1:3
            opt.g[3 * (a - 1) + k] = G[k, a]
        end
    end
    mul!(opt.gq, ri.Binv', opt.g)
    for (m, p) in enumerate(ri.primitives)
        opt.s[m] = _difference(p, ri.q[m], opt.q0[m])
        opt.y[m] = opt.gq[m] - opt.gq0[m]
    end
    _bfgs_update!(opt.Hinv, opt.v, opt.s, opt.y, T(1.0e-8))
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
    optimize(evaluator, mol::Molecule; optimizer = RICOptimizer{T}(), constraints = Constraint{T}[],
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
With `constraints` the starting geometry is first moved onto them by [`restore_constraints!`](@ref),
and the gradient written to the log, tested by `converged` and returned is the gradient projected
off the constraint rows (a frozen atom's is zero); see [`RICOptimizer`](@ref) and [`CartesianBFGS`](@ref)
for the step ([`CartesianLBFGS`](@ref) takes no constraints). Throws an
`ArgumentError` for a constraint atom outside `mol`, for a starting geometry the restore cannot move
onto the constraints, for dependent constraints
and for internals that exceed `memory_limit_bytes`.
"""
function optimize(
        evaluator, mol::Molecule{T}; optimizer::AbstractOptimizer = RICOptimizer{T}(),
        constraints::AbstractVector{Constraint{T}} = Constraint{T}[],
        options::OptimizationOptions{T} = OptimizationOptions{T}(), log::Union{Nothing, Base.IO} = nothing,
        trajectory::Union{Nothing, Base.IO} = nothing, memory_limit_bytes::Int = 2^31,
    ) where {T <: AbstractFloat}
    cs = Vector{Constraint{T}}(undef, length(constraints))
    for (k, c) in enumerate(constraints)
        cs[k] = c
    end
    bound = _bind(optimizer, evaluator, mol, options, memory_limit_bytes, cs)
    X = _coordinates(bound.mol)
    isempty(cs) || restore_constraints!(X, cs, bound.cws) ||
        throw(ArgumentError(@msg("geometry: the restore cannot move the starting geometry onto the $(length(cs)) constraints")))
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
