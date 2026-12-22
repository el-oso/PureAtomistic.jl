"""
    CartesianBFGS{T}(; initial_hessian = :lindh_simplified)

The quasi-Newton minimizer in Cartesian coordinates of the oracle's `bfgs.rs`, which its `optimize`
command runs. The inverse Hessian starts at the inverse of the model Hessian `initial_hessian` at the
starting geometry (`:lindh_simplified` or the Lindh (1995) form `:lindh`, [`model_hessian!`](@ref); the Lindh form is positive semidefinite, so `0.05` is added to its diagonal as the simplified form does). Each step takes
`p = −H⁻¹ g`; when `p` is not a descent direction (`gᵀp ≥ 0`) the inverse Hessian is reset to its
start and `p = −g`. `p` is scaled so that no atom moves more than 0.10 bohr, the line search of
[`RICOptimizer`](@ref) (Armijo, `c₁ = 1e-4`, quadratic interpolation, a trial accepted below
`α = 1e-4`) runs along it, and the inverse Hessian takes the BFGS update unless `sᵀy ≤ 1e-10`.

With constraints (`optimize(...; constraints)`) the step is the [`range_space_step!`](@ref) of
`½ dᵀ H d + gᵀ d` subject to `B_c d = −r` from the same inverse Hessian, scaled to the same 0.10 bohr
per atom; every trial of the line search is moved onto the constraints by
[`restore_constraints!`](@ref), the inverse Hessian takes the same BFGS update and is never reset,
and the gradient that the convergence test sees is projected off the constraint rows, as for
`RICOptimizer`.

With `options.require_all = false` the optimizer's test is the oracle's Cartesian one, the
Euclidean norm of the gradient below `grad_tol`; otherwise it is [`converged`](@ref) of the options.
Throws an `ArgumentError` for another `initial_hessian`.
"""
mutable struct CartesianBFGS{T <: AbstractFloat, F} <: AbstractOptimizer
    const options::OptimizationOptions{T}
    const evaluator::F
    const mol::Molecule{T, Vector{Atom{T}}}
    const H::Matrix{T}
    const H0::Matrix{T}
    const g::Vector{T}
    const g0::Vector{T}
    const p::Vector{T}
    const s::Vector{T}
    const y::Vector{T}
    const v::Vector{T}
    const Xt::Matrix{T}
    const Gp::Matrix{T}
    const cs::Vector{Constraint{T}}
    const cws::ConstraintWorkspace{T}
    const qws::RangeSpaceWorkspace{T}
    const initial_hessian::Symbol
    evaluations::Int
end

function CartesianBFGS{T}(; initial_hessian::Symbol = :lindh_simplified) where {T <: AbstractFloat}
    initial_hessian in (:lindh_simplified, :lindh) ||
        throw(ArgumentError(@msg("geometry: CartesianBFGS has the initial Hessian :lindh_simplified or :lindh, got :$(initial_hessian)")))
    return _cartesian_bfgs(T, initial_hessian, nothing, Molecule(Atom{T}[]), OptimizationOptions{T}(), Constraint{T}[], 2^31)
end

CartesianBFGS(; kw...) = CartesianBFGS{Float64}(; kw...)

"""
    CartesianLBFGS{T}(; m = 10)

The limited-memory BFGS minimizer in Cartesian coordinates of the oracle's `lbfgs.rs`: the step
`p = −H g` by the two-loop recursion over the last `m` pairs of steps and gradient changes from
`H₀ = I`, with no curvature check and no step cap, and the line search of [`RICOptimizer`](@ref)
along it. With `options.require_all = false` the optimizer's test is the Euclidean norm of the
gradient below `grad_tol`; otherwise it is [`converged`](@ref) of the options. It takes no
constraints: `optimize` with constraints throws an `ArgumentError` naming `CartesianBFGS` and
`RICOptimizer`. Throws an `ArgumentError` for `m < 1`.
"""
mutable struct CartesianLBFGS{T <: AbstractFloat, F} <: AbstractOptimizer
    const m::Int
    const options::OptimizationOptions{T}
    const evaluator::F
    const mol::Molecule{T, Vector{Atom{T}}}
    const S::Matrix{T}
    const Y::Matrix{T}
    const ρ::Vector{T}
    const α::Vector{T}
    const g::Vector{T}
    const g0::Vector{T}
    const p::Vector{T}
    const Xt::Matrix{T}
    const Gp::Matrix{T}
    const cs::Vector{Constraint{T}}
    const cws::ConstraintWorkspace{T}
    count::Int
    newest::Int
    evaluations::Int
end

function CartesianLBFGS{T}(; m::Int = 10) where {T <: AbstractFloat}
    m >= 1 || throw(ArgumentError(@msg("geometry: CartesianLBFGS needs m of at least 1, got $(m)")))
    return _cartesian_lbfgs(T, m, nothing, Molecule(Atom{T}[]), OptimizationOptions{T}())
end

CartesianLBFGS(; kw...) = CartesianLBFGS{Float64}(; kw...)

const _CartesianOptimizer{T} = Union{CartesianBFGS{T}, CartesianLBFGS{T}}

# The bytes a bound `CartesianBFGS` allocates for `n` atoms and `m` constraint rows: `H` and `H0`
# (`H0` only without constraints), six vectors of `3n`, `Xt` and `Gp`, and the constraint and
# range-space workspaces with constraints. The start `:lindh` adds the transient `LindhWorkspace`
# (`n² + 3n + 24` entries of `T` and `n + 4` integers).
function _cartesian_bfgs_bytes(::Type{T}, n::Int, m::Int, initial_hessian::Symbol = :lindh_simplified) where {T}
    k = 3n
    lindh = initial_hessian === :lindh && n > 0 ? sizeof(T) * (n^2 + 3n + 24) + sizeof(Int) * (n + 4) : 0
    return sizeof(T) * ((iszero(m) ? 2 : 1) * k^2 + 8k) + (iszero(m) ? 0 : _constraint_bytes(T, n, m) + _range_space_bytes(T, k, m)) + lindh
end

# The bytes a bound `CartesianLBFGS` with `m` pairs allocates for `n` atoms: `S` and `Y`
# (`3n × m`), `ρ` and `α`, three vectors of `3n`, `Xt` and `Gp`.
_cartesian_lbfgs_bytes(::Type{T}, n::Int, m::Int) where {T} = sizeof(T) * (6n * m + 2m + 15n)

# The Lindh model Hessian with `0.05` on the diagonal: its six zero modes would make the Cholesky
# factorization of the inverse fail.
function _lindh_start!(H::Matrix{T}, ws::LindhWorkspace{T}, mol::Molecule) where {T}
    model_hessian!(H, ws, mol, Val(:lindh))
    for c in axes(H, 1)
        H[c, c] += T(_DIAGONAL_SHIFT)
    end
    return H
end

function _cartesian_bfgs(::Type{T}, initial_hessian::Symbol, evaluator, mol::Molecule{T, Vector{Atom{T}}}, options, cs::Vector{Constraint{T}}, memory_limit_bytes::Int) where {T}
    n = length(mol.atoms)
    k = 3n
    m = _row_count(cs)
    H = zeros(T, k, k)
    H0 = zeros(T, isempty(cs) ? k : 0, isempty(cs) ? k : 0)
    if n > 0
        if initial_hessian === :lindh
            _lindh_start!(H, LindhWorkspace{T}(n), mol)
        else
            model_hessian!(H, ModelHessianWorkspace{T}(n), mol, Val(:lindh_simplified))
        end
        _spd_inverse!(H, H, "the model Hessian")
        isempty(cs) && copyto!(H0, H)
    end
    return CartesianBFGS{T, typeof(evaluator)}(
        options, evaluator, mol, H, H0, zeros(T, k), zeros(T, k), zeros(T, k), zeros(T, k), zeros(T, k), zeros(T, k),
        zeros(T, 3, n), zeros(T, 3, n), cs, ConstraintWorkspace{T}(isempty(cs) ? 0 : n, m; memory_limit_bytes),
        RangeSpaceWorkspace{T}(isempty(cs) ? 0 : k, m; memory_limit_bytes), initial_hessian, 0,
    )
end

function _cartesian_lbfgs(::Type{T}, m::Int, evaluator, mol::Molecule{T, Vector{Atom{T}}}, options) where {T}
    k = 3 * length(mol.atoms)
    return CartesianLBFGS{T, typeof(evaluator)}(
        m, options, evaluator, mol, zeros(T, k, m), zeros(T, k, m), zeros(T, m), zeros(T, m),
        zeros(T, k), zeros(T, k), zeros(T, k), zeros(T, 3, k ÷ 3), zeros(T, 3, k ÷ 3), Constraint{T}[],
        ConstraintWorkspace{T}(0, 0), 0, 0, 0,
    )
end

function _bind(opt::CartesianBFGS{T}, evaluator, mol::Molecule, options::OptimizationOptions{T}, memory_limit_bytes::Int, cs::Vector{Constraint{T}} = Constraint{T}[]) where {T}
    template = _template(mol)
    n = length(template.atoms)
    _check_constraint_atoms(cs, n)
    _check_memory("optimize", _cartesian_bfgs_bytes(T, n, _row_count(cs), opt.initial_hessian), memory_limit_bytes)
    return _cartesian_bfgs(T, opt.initial_hessian, evaluator, template, options, cs, memory_limit_bytes)
end

function _bind(opt::CartesianLBFGS{T}, evaluator, mol::Molecule, options::OptimizationOptions{T}, memory_limit_bytes::Int, cs::Vector{Constraint{T}} = Constraint{T}[]) where {T}
    isempty(cs) ||
        throw(ArgumentError(@msg("geometry: CartesianLBFGS takes no constraints (it holds no Hessian to pose the constrained step with); use CartesianBFGS() or RICOptimizer()")))
    template = _template(mol)
    _check_memory("optimize", _cartesian_lbfgs_bytes(T, length(template.atoms), opt.m), memory_limit_bytes)
    return _cartesian_lbfgs(T, opt.m, evaluator, template, options)
end

# A Cartesian optimizer has no primitives to rebuild; `step!` never reports `:topology_changed`.
_rebuild(opt::_CartesianOptimizer, X::Matrix, memory_limit_bytes::Int) = opt

converged(opt::_CartesianOptimizer, state::OptimizationState) = _cartesian_converged(opt.options, state)

function _cartesian_converged(o::OptimizationOptions{T}, state::OptimizationState{T}) where {T}
    o.require_all && return converged(o, state)
    return sqrt(sum(abs2, state.G)) < o.grad_tol
end

# Scale `p` so that no atom moves more than `cap`, the trust radius of the oracle's `bfgs.rs`.
function _cap_atoms!(p::Vector{T}, cap::T) where {T}
    d2 = zero(T)
    for a in 1:(length(p) ÷ 3)
        d2 = max(d2, p[3a - 2]^2 + p[3a - 1]^2 + p[3a]^2)
    end
    d = sqrt(d2)
    if d > cap
        scale = cap / d
        for i in eachindex(p)
            p[i] *= scale
        end
    end
    return p
end

# The full gradient of the state into `opt.g`, and a copy into `opt.g0`. With constraints `opt.g` is
# already the full gradient of the last evaluation, which is that of the state.
function _load_gradient!(opt::_CartesianOptimizer, state::OptimizationState)
    n = size(state.X, 2)
    size(state.X) == size(opt.Xt) ||
        throw(DimensionMismatch(@msg("geometry: the state must be 3 × $(size(opt.Xt, 2)) for $(size(opt.Xt, 2)) atoms, got 3 × $(n)")))
    if isempty(opt.cs)
        for a in 1:n, k in 1:3
            opt.g[3 * (a - 1) + k] = state.G[k, a]
        end
    end
    copyto!(opt.g0, opt.g)
    return nothing
end

# After the line search: the full gradient `G` into `opt.g` when it is not there already, the step
# into `s` and the gradient change into `y`, both from the geometry `X` the step started from.
function _step_pair!(s::AbstractVector{T}, y::AbstractVector{T}, opt::_CartesianOptimizer{T}, X::Matrix{T}, G::Matrix{T}) where {T}
    if isempty(opt.cs)
        for a in axes(G, 2), k in 1:3
            opt.g[3 * (a - 1) + k] = G[k, a]
        end
    end
    for a in axes(X, 2), k in 1:3
        i = 3 * (a - 1) + k
        s[i] = opt.Xt[k, a] - X[k, a]
        y[i] = opt.g[i] - opt.g0[i]
    end
    return nothing
end

"""
    step!(opt::CartesianBFGS, state::OptimizationState) -> Symbol
    step!(opt::CartesianLBFGS, state::OptimizationState) -> Symbol

One step of a Cartesian optimizer bound by [`optimize`](@ref): moves `state` to the accepted point of
the line search (its geometry, energy, gradient, `ΔE`, `dx_max` and `step`) and returns `:stepped`.
The evaluator is called once per trial, and its errors propagate. `state` must be the point the
optimizer last accepted, or the point it was bound at. Throws an `ArgumentError` for an optimizer not
bound by `optimize` and a `DimensionMismatch` for a `state` of another size.
"""
step!(opt::_CartesianOptimizer, state::OptimizationState) = _step!(opt, state)

_step!(::CartesianBFGS{T, Nothing}, ::OptimizationState{T}) where {T} =
    throw(ArgumentError(@msg("geometry: this CartesianBFGS is not bound to an evaluator; pass it to optimize")))
_step!(::CartesianLBFGS{T, Nothing}, ::OptimizationState{T}) where {T} =
    throw(ArgumentError(@msg("geometry: this CartesianLBFGS is not bound to an evaluator; pass it to optimize")))

function _step!(opt::CartesianBFGS{T}, state::OptimizationState{T}) where {T}
    _load_gradient!(opt, state)
    X = state.X
    if isempty(opt.cs)
        mul!(opt.p, opt.H, opt.g)
        dot_gp = zero(T)
        for i in eachindex(opt.p)
            opt.p[i] = -opt.p[i]
            dot_gp += opt.g[i] * opt.p[i]
        end
        # Not a descent direction: restart from the model and take steepest descent.
        if dot_gp >= 0
            copyto!(opt.H, opt.H0)
            for i in eachindex(opt.p)
                opt.p[i] = -opt.g[i]
            end
        end
    else
        cws = opt.cws
        constraint_rows!(cws.Bc, cws.r, opt.cs, X)
        range_space_step!(opt.p, opt.qws, opt.H, opt.g, opt.cs, cws.Bc, cws.r)
    end
    _cap_atoms!(opt.p, T(0.1))
    E, G, α = _line_search!(opt, X, state.E)
    _step_pair!(opt.s, opt.y, opt, X, G)
    _accept!(state, opt, E, G, α)
    _bfgs_update!(opt.H, opt.v, opt.s, opt.y, T(1.0e-10))
    return :stepped
end

function _step!(opt::CartesianLBFGS{T}, state::OptimizationState{T}) where {T}
    _load_gradient!(opt, state)
    X = state.X
    S, Y, ρ, alphas = opt.S, opt.Y, opt.ρ, opt.α
    m, c, newest = opt.m, opt.count, opt.newest
    # Two-loop recursion, newest pair first, then oldest first, from H₀ = I.
    copyto!(opt.p, opt.g)
    for t in 0:(c - 1)
        j = mod1(newest - t, m)
        sq = zero(T)
        for i in axes(S, 1)
            sq += S[i, j] * opt.p[i]
        end
        alphas[j] = ρ[j] * sq
        for i in axes(Y, 1)
            opt.p[i] -= alphas[j] * Y[i, j]
        end
    end
    for t in (c - 1):-1:0
        j = mod1(newest - t, m)
        yr = zero(T)
        for i in axes(Y, 1)
            yr += Y[i, j] * opt.p[i]
        end
        b = ρ[j] * yr
        for i in axes(S, 1)
            opt.p[i] += S[i, j] * (alphas[j] - b)
        end
    end
    for i in eachindex(opt.p)
        opt.p[i] = -opt.p[i]
    end
    E, G, α = _line_search!(opt, X, state.E)
    j = mod1(newest + 1, m)
    _step_pair!(view(S, :, j), view(Y, :, j), opt, X, G)
    ys = zero(T)
    for i in axes(S, 1)
        ys += S[i, j] * Y[i, j]
    end
    ρ[j] = inv(ys)
    opt.newest = j
    opt.count = min(c + 1, m)
    _accept!(state, opt, E, G, α)
    return :stepped
end
