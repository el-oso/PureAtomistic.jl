# The candidate kernels of the constrained-step gate (`bench/geometry_qp/gate.jl`): each solves
#
#     min ½ dᵀ H d + gᵀ d   subject to   C d = −r
#
# for a symmetric positive definite `H` and a `C` of full row rank, the PureQP packages as the rows
# `l = u = −r` of `l ≤ C d ≤ u`. The direct KKT solves live in `constrained_step_kernels.jl`, a
# module that depends on LinearAlgebra alone. The solvers here run at an accuracy of 1e-12 where they
# have a tolerance, so that every candidate returns the step the KKT solve returns to rounding.
module ConstrainedStepScan

include(joinpath(@__DIR__, "constrained_step_kernels.jl"))

using .ConstrainedStepKernels
using LinearAlgebra: dot, mul!
using StrictMode: @strict_policy
import Optim
import Optimization
import OptimizationOptimJL   # declares Optim.jl's algorithms to Optimization.jl
import PureDAQP
import PureIPM
import PureQPBase

export QPStep, daqp_workspace, ipm_workspace, daqp_step, ipm_step, ipnewton_step
export KKTWorkspace, kkt_assemble!, kkt_getrf_step!, kkt_lu_step, kkt_bk_step

# The tolerance of the iterative candidates.
const TOLERANCE = 1.0e-12

"""
    QPStep(ws, l)

A PureQP workspace `ws` with the buffer `l` that holds the bounds `l = u = −r`.
"""
struct QPStep{W, T <: AbstractFloat}
    ws::W
    l::Vector{T}
end

"""
    daqp_workspace(H, g, C, r) -> QPStep

The PureDAQP `ActiveSet()` workspace of the problem, built once for the sizes of `H` and `C`.
"""
function daqp_workspace(H::Matrix{T}, g::Vector{T}, C::Matrix{T}, r::Vector{T}) where {T}
    l = -r
    return QPStep(PureDAQP.setup(H, g, C, l, l, PureDAQP.ActiveSet()), l)
end

"""
    ipm_workspace(H, g, C, r) -> QPStep

The PureIPM `InteriorPoint()` workspace of the problem, at `TOLERANCE`.
"""
function ipm_workspace(H::Matrix{T}, g::Vector{T}, C::Matrix{T}, r::Vector{T}) where {T}
    l = -r
    return QPStep(PureIPM.setup(H, g, C, l, l, PureIPM.InteriorPoint(); eps_abs = TOLERANCE, eps_rel = TOLERANCE), l)
end

@noinline _unsolved(solver::String, status::PureQPBase.Status) = throw(ErrorException(string("qp gate: ", solver, " returned ", repr(status))))

function _bounds!(l::Vector{T}, r::Vector{T}) where {T}
    length(l) == length(r) || throw(DimensionMismatch("qp gate: r must have $(length(l)) entries, got $(length(r))"))
    for i in eachindex(l, r)
        l[i] = -r[i]
    end
    return l
end

"""
    daqp_step(dx, w::QPStep, H, g, C, r) -> dx

The constrained step by `PureDAQP.update!` of `P = H`, `q = g`, `A = C`, `l = u = −r` and `solve!`.
It allocates, because a new `P` and `A` rebuild the workspace's reduction. Throws unless the status
is `SOLVED`.
"""
function daqp_step(dx::Vector{T}, w::QPStep, H::Matrix{T}, g::Vector{T}, C::Matrix{T}, r::Vector{T}) where {T}
    l = _bounds!(w.l, r)
    PureDAQP.update!(w.ws; P = H, q = g, A = C, l, u = l)
    sol = PureDAQP.solve!(w.ws)
    sol.status === PureQPBase.SOLVED || _unsolved("PureDAQP", sol.status)
    copyto!(dx, sol.x)
    return dx
end

"""
    ipm_step(dx, w::QPStep, H, g, C, r) -> dx

The constrained step by `PureIPM.update!` and `solve!`, as `daqp_step`.
"""
function ipm_step(dx::Vector{T}, w::QPStep, H::Matrix{T}, g::Vector{T}, C::Matrix{T}, r::Vector{T}) where {T}
    l = _bounds!(w.l, r)
    PureIPM.update!(w.ws; P = H, q = g, A = C, l, u = l)
    sol = PureIPM.solve!(w.ws)
    sol.status === PureQPBase.SOLVED || _unsolved("PureIPM", sol.status)
    copyto!(dx, sol.x)
    return dx
end

# The problem data of `ipnewton_step`, as the parameter of the Optimization.jl callbacks.
struct _QPData{T <: AbstractFloat}
    H::Matrix{T}
    g::Vector{T}
    C::Matrix{T}
    r::Vector{T}
end

_objective(x, p::_QPData) = dot(x, p.H * x) / 2 + dot(p.g, x)

function _gradient!(G, x, p::_QPData)
    mul!(G, p.H, x)
    for i in eachindex(G, p.g)
        G[i] += p.g[i]
    end
    return G
end

function _hessian!(Hh, x, p::_QPData)
    copyto!(Hh, p.H)
    return Hh
end

function _constraints!(res, x, p::_QPData)
    mul!(res, p.C, x)
    for i in eachindex(res, p.r)
        res[i] += p.r[i]
    end
    return res
end

function _constraint_jacobian!(J, x, p::_QPData)
    copyto!(J, p.C)
    return J
end

function _constraint_hessians!(Hs, x, p::_QPData)
    foreach(h -> fill!(h, 0), Hs)
    return Hs
end

"""
    ipnewton_step(dx, H, g, C, r) -> dx

The constrained step by Optimization.jl's `IPNewton` (Optim.jl's interior-point Newton method) with
the equality constraints `C d + r = 0`, the analytic gradient, Hessian, constraint Jacobian and
constraint Hessians, started at `d = 0`. It builds the problem on every call and allocates.
"""
function ipnewton_step(dx::Vector{T}, H::Matrix{T}, g::Vector{T}, C::Matrix{T}, r::Vector{T}) where {T}
    fill!(dx, zero(T))
    f = Optimization.OptimizationFunction(
        _objective; grad = _gradient!, hess = _hessian!, cons = _constraints!,
        cons_j = _constraint_jacobian!, cons_h = _constraint_hessians!,
    )
    prob = Optimization.OptimizationProblem(f, dx, _QPData(H, g, C, r); lcons = zeros(T, length(r)), ucons = zeros(T, length(r)))
    sol = Optimization.solve(prob, Optim.IPNewton(); g_tol = TOLERANCE, x_abstol = zero(T), f_abstol = zero(T), f_reltol = zero(T))
    Optimization.SciMLBase.successful_retcode(sol) || throw(ErrorException("qp gate: IPNewton returned $(sol.retcode)"))
    copyto!(dx, sol.u)
    return dx
end

# Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
