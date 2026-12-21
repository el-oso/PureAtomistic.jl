# One BFGS and one L-BFGS step of Optim.jl driven through its per-iteration functions
# (`initial_state`, `update_state!`, `update_fgh!`, `accept_step!`), on an all-pairs Morse energy of
# the flattened coordinates. The objective is a concrete `AbstractObjective` that caches the last
# point, so the step after the line search reuses the line search's last evaluation. The step of
# `BFGS` starts at an initial inverse Hessian given as a stored matrix and caps the first trial of the
# line search at a largest per-atom displacement; `LBFGS` starts at the identity (`scaleinvH0 = false`).
module OptimStepScan

import Optim
using LinearAlgebra: dot
using StrictMode: @strict_policy

const NLSolversBase = Optim.NLSolversBase
const LineSearches = Optim.LineSearches

export MorseFlat, Objective, AtomCap, StoredMatrix, bfgs_method, lbfgs_method, start, step!

"""
    MorseFlat{T}(De, a, re)

The sum over all atom pairs of `De (1 − exp(−a (r − re)))²` on the flattened coordinates
`x = vec(X)`, `X` the `3 × natom` positions. Writes the gradient into `G` and returns the energy.
"""
struct MorseFlat{T <: AbstractFloat}
    De::T
    a::T
    re::T
end

function (m::MorseFlat{T})(G::Vector{T}, x::Vector{T}) where {T}
    n = length(x) ÷ 3
    fill!(G, zero(T))
    E = zero(T)
    for j in 1:n, i in 1:(j - 1)
        dx = x[3i - 2] - x[3j - 2]
        dy = x[3i - 1] - x[3j - 1]
        dz = x[3i] - x[3j]
        r = sqrt(dx * dx + dy * dy + dz * dz)
        ex = exp(-m.a * (r - m.re))
        E += m.De * (1 - ex)^2
        g = 2 * m.De * m.a * (1 - ex) * ex / r
        G[3i - 2] += g * dx
        G[3i - 1] += g * dy
        G[3i] += g * dz
        G[3j - 2] -= g * dx
        G[3j - 1] -= g * dy
        G[3j] -= g * dz
    end
    return E
end

"""
    Objective{T}(f, n)

The objective of Optim's per-iteration functions: `f(G, x)` writes the gradient into `G` and returns
the energy. The last point evaluated, its energy and gradient are kept, so a second request at the
same point does not call `f`. `calls` counts the calls of `f`.
"""
mutable struct Objective{T <: AbstractFloat, F} <: NLSolversBase.AbstractObjective
    const f::F
    const x::Vector{T}
    const G::Vector{T}
    E::T
    calls::Int
end

Objective{T}(f, n::Int) where {T} = Objective{T, typeof(f)}(f, fill(T(NaN), n), zeros(T, n), T(NaN), 0)

function _evaluate!(o::Objective{T}, x::AbstractVector) where {T}
    if iszero(o.calls) || o.x != x
        copyto!(o.x, x)
        o.E = o.f(o.G, o.x)
        o.calls += 1
    end
    return nothing
end

NLSolversBase.value!(o::Objective, x) = (_evaluate!(o, x); o.E)
NLSolversBase.gradient!(o::Objective, x) = (_evaluate!(o, x); o.G)
NLSolversBase.value_gradient!(o::Objective, x) = (_evaluate!(o, x); (o.E, o.G))
NLSolversBase.value_jvp!(o::Objective, x, v) = (_evaluate!(o, x); (o.E, dot(o.G, v)))
NLSolversBase.jvp!(o::Objective, x, v) = (_evaluate!(o, x); dot(o.G, v))

"""
    AtomCap{T}(cap)

The initial trial step of the line search: `α = min(1, cap / d)`, `d` the largest per-atom length of
the search direction, so that no atom moves more than `cap` on the first trial.
"""
struct AtomCap{T <: AbstractFloat}
    cap::T
end

function (c::AtomCap{T})(ls, state, phi_0, dphi_0, df) where {T}
    s = state.s
    d2 = zero(T)
    for a in 1:(length(s) ÷ 3)
        d2 = max(d2, s[3a - 2]^2 + s[3a - 1]^2 + s[3a]^2)
    end
    d = sqrt(d2)
    state.alpha = d > c.cap ? c.cap / d : one(T)
    return state.alpha
end

"""
    StoredMatrix(M)

The initial inverse Hessian of `BFGS`: returns the stored matrix `M` for any point.
"""
struct StoredMatrix{T <: AbstractFloat}
    M::Matrix{T}
end
(s::StoredMatrix)(x) = s.M

# Armijo backtracking with quadratic interpolation (c₁ = 1e-4, each trial in [0.1α, 0.5α]).
_armijo(::Type{T}) where {T} = LineSearches.BackTracking{T}(; c_1 = T(1.0e-4), ρ_hi = T(0.5), ρ_lo = T(0.1), order = 2)

bfgs_method(H0inv::Matrix{T}, cap::T) where {T} =
    Optim.BFGS(; alphaguess = AtomCap{T}(cap), linesearch = _armijo(T), initial_invH = StoredMatrix{T}(H0inv))

lbfgs_method(::Type{T}, m::Int) where {T} =
    Optim.LBFGS(; m, alphaguess = LineSearches.InitialStatic(; alpha = one(T)), linesearch = _armijo(T), scaleinvH0 = false)

const OPTIONS = Optim.Options()

"""
    start(method, o::Objective, x0) -> state

The state of `method` at `x0`, with the first evaluation.
"""
start(method, o::Objective, x0::Vector) = Optim.initial_state(method, OPTIONS, o, x0)

"""
    step!(state, o::Objective, method) -> Bool

One iteration: the search direction and line search, the gradient at the accepted point and the
update of the quasi-Newton approximation. Returns whether the step was accepted.
"""
function step!(state, o::Objective, method)
    Optim.update_state!(o, state, method) && return false
    Optim.update_fgh!(o, state, method)
    return Optim.accept_step!(o, state, method, OPTIONS)
end

@strict_policy (:typestable, :noboxing)
@strict_policy :noalloc only = r"!$"

end
