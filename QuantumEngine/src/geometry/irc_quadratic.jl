# The step of `irc` along the steepest-descent path of the local quadratic model of the energy.

"""
    IRCQuadraticWorkspace{T}(natom)

The buffers of [`irc_quadratic_step!`](@ref) for `natom` atoms: a `ReducedWorkspace` and four vectors of
`3natom` entries. Throws an `ArgumentError` for `natom < 0`.
"""
struct IRCQuadraticWorkspace{T <: AbstractFloat}
    red::ReducedWorkspace{T}
    q::Vector{T}
    z::Vector{T}
    g::Vector{T}
    x::Vector{T}
    cs::Vector{Constraint{T}}
    function IRCQuadraticWorkspace{T}(natom) where {T}
        natom >= 0 ||
            throw(ArgumentError(@msg("geometry: the IRC workspace needs at least 0 atoms, got $(natom)")))
        N = 3natom
        return new{T}(ReducedWorkspace{T}(natom, 0), zeros(T, N), zeros(T, N), zeros(T, N), zeros(T, N), Constraint{T}[])
    end
end

# The nodes and weights of the 5-point Gauss–Legendre rule on (0, 1).
const IRC_NODES = (0.046910077030668, 0.23076534494715845, 0.5, 0.7692346550528415, 0.953089922969332)
const IRC_WEIGHTS = (0.11846344252809454, 0.23931433524968324, 0.28444444444444444, 0.23931433524968324, 0.11846344252809454)
# The panels that bound the search for the path parameter. They double in length unless a mode grows, and a growing mode
# gains a factor e every two panels.
const IRC_MAX_PANELS = 200

# The gradient norm of the model at the path parameter `t`, `√Σ (g_i exp(−b_i t))²`. A mode without a gradient
# component stays without one.
function _model_gnorm(g::AbstractVector{T}, b::AbstractVector{T}, t::T) where {T}
    a = zero(T)
    for i in eachindex(g, b)
        iszero(g[i]) || (a += (g[i] * exp(-b[i] * t))^2)
    end
    return sqrt(a)
end

# The arc length of the model's path from `t` to `t + h`.
function _model_arc(g::AbstractVector{T}, b::AbstractVector{T}, t::T, h::T) where {T}
    a = zero(T)
    for k in eachindex(IRC_NODES, IRC_WEIGHTS)
        a += T(IRC_WEIGHTS[k]) * _model_gnorm(g, b, t + T(IRC_NODES[k]) * h)
    end
    return a * h
end

# The parameter `t` at which the steepest-descent path of the quadratic model with the gradient `g ≠ 0` and the
# curvatures `b` (both in the eigenbasis) has the arc length `s`, and the length reached: `(t, s)`, or `(Inf, l)` with
# `l < s` when the path ends at the model's minimum. The first panel is so short that no exponent changes
# by more than 1/2 in it; the panels double, as the decaying modes that needed a short one die out, but stay short on the scale of a
# growing mode.
function _quadratic_parameter(g::AbstractVector{T}, b::AbstractVector{T}, s::T) where {T}
    bmax, bneg, bmin = zero(T), zero(T), T(Inf)
    for i in eachindex(g, b)
        iszero(g[i]) && continue
        bmax = max(bmax, abs(b[i]))
        bneg = max(bneg, -b[i])
        bmin = min(bmin, b[i])
    end
    straight = s / _model_gnorm(g, b, zero(T))
    h = iszero(bmax) ? straight : min(straight, 1 / (2 * bmax))
    hmax = iszero(bneg) ? T(Inf) : 1 / (2 * bneg)
    t, done = zero(T), zero(T)
    for _ in 1:IRC_MAX_PANELS
        l = _model_arc(g, b, t, h)
        if done + l >= s
            # Newton steps on the arc length within the panel; its derivative is the model's gradient norm.
            u = h * (s - done) / l
            for _ in 1:20
                du = (_model_arc(g, b, t, u) - (s - done)) / _model_gnorm(g, b, t + u)
                u = clamp(u - du, zero(T), h)
                abs(du) <= 8 * eps(T) * (t + u) && break
            end
            return t + u, s
        end
        done += l
        t += h
        # Every mode decays at least as fast as `bmin`: the rest of the path is at most the norm over `bmin`.
        bmin > 0 && _model_gnorm(g, b, t) <= eps(T) * s * bmin && break
        h = min(2h, hmax)
    end
    bmin > 0 ||
        throw(ArgumentError(@msg("geometry: the path of the quadratic model does not reach the length $(Float64(s)): its gradient norm is $(Float64(_model_gnorm(g, b, zero(T)))) and its lowest curvature $(Float64(bmin))")))
    return T(Inf), done
end

"""
    irc_quadratic_step!(X, ws::IRCQuadraticWorkspace, H, G, masses, s) -> l

Move `X` (`3 × natom`, bohr) by the arc length `s` (amu^½ bohr) along the steepest-descent path of the quadratic model
with the gradient `G` (`3 × natom`, Ha/bohr) and the Hessian `H` (`3natom × 3natom`, Ha/bohr²) at `X`, in
mass-weighted coordinates without the rigid motions (`masses` in amu), and return the length `l` of the step. In the eigenbasis
of the reduced mass-weighted Hessian, with the curvatures `b_i` and gradient components `g_i`, the path
is `x_i(t) = −(g_i / b_i)(1 − exp(−b_i t))` (`−g_i t` for `b_i = 0`), and `t` follows from the arc length
`s = ∫₀ᵗ √Σ (g_i exp(−b_i t'))² dt'`. When the path ends at the minimum of the model before `s`, `X` moves there and `l < s`; otherwise `l = s`, to
the relative 1e-7 of the integration of the arc length.
The step needs no evaluation of the energy. Allocates nothing. Throws an `ArgumentError` for an `s` that is not positive and finite and for
a gradient whose reduced norm is zero or not finite or too small to reach `s`, and a `DimensionMismatch` for arguments that do not match `ws`.
"""
function irc_quadratic_step!(X::AbstractMatrix{T}, ws::IRCQuadraticWorkspace{T}, H::AbstractMatrix{T}, G::AbstractMatrix{T}, masses::AbstractVector{T}, s::Real) where {T}
    n = ws.red.natom
    Base.require_one_based_indexing(X, G, masses)
    size(G) == (3, n) ||
        throw(DimensionMismatch(@msg("geometry: the IRC step is for $(n) atoms, got a gradient of $(size(G, 1)) × $(size(G, 2))")))
    ds = T(s)
    (isfinite(ds) && ds > 0) ||
        throw(ArgumentError(@msg("geometry: the IRC step must be positive and finite, got $(Float64(s))")))
    b, V, Z = _reduced_eigen!(ws.red, H, X, masses, ws.cs)
    nz = length(b)
    for a in 1:n, k in 1:3
        ws.q[3 * (a - 1) + k] = G[k, a] / sqrt(masses[a])
    end
    z, g, x = view(ws.z, 1:nz), view(ws.g, 1:nz), view(ws.x, 1:nz)
    mul!(z, Z', ws.q)
    mul!(g, V', z)
    g0 = _model_gnorm(g, b, zero(T))
    (isfinite(g0) && g0 > 0) ||
        throw(ArgumentError(@msg("geometry: the IRC step needs a gradient of nonzero, finite norm, got $(Float64(g0))")))
    t, l = _quadratic_parameter(g, b, ds)
    for i in 1:nz
        if iszero(g[i])
            x[i] = zero(T)
        elseif isinf(t)
            x[i] = -g[i] / b[i]
        elseif iszero(b[i])
            x[i] = -g[i] * t
        else
            x[i] = g[i] * expm1(-b[i] * t) / b[i]
        end
    end
    mul!(z, V, x)
    mul!(ws.q, Z, z)
    for a in 1:n, k in 1:3
        X[k, a] += ws.q[3 * (a - 1) + k] / sqrt(masses[a])
    end
    return l
end

# The state of a branch under the quadratic rule: the Cartesian Hessian `H` of the last point where one was computed,
# Bofill-updated from the gradients of the points after it, and the last geometry and gradient.
struct _QuadraticRun{T <: AbstractFloat}
    ws::IRCQuadraticWorkspace{T}
    pws::PRFOWorkspace{T}
    H::Matrix{T}
    X::Matrix{T}
    G::Matrix{T}
    s::Vector{T}
    y::Vector{T}
end
_QuadraticRun{T}(n::Int) where {T} = _QuadraticRun{T}(
    IRCQuadraticWorkspace{T}(n), PRFOWorkspace{T}(3n), zeros(T, 3n, 3n), zeros(T, 3, n), zeros(T, 3, n), zeros(T, 3n), zeros(T, 3n),
)

function _quadratic_start!(run::_QuadraticRun{T}, H::Matrix{T}, X::Matrix{T}, G::Matrix{T}) where {T}
    copyto!(run.H, H)
    copyto!(run.X, X)
    copyto!(run.G, G)
    return run
end

# The Hessian updated with the gradient `G` at `X`, unless `run.H` is that of `X` already (`fresh`), then `X` moved by
# `irc_quadratic_step!`; the length of the step.
function _quadratic_advance!(run::_QuadraticRun{T}, X::Matrix{T}, G::Matrix{T}, masses::Vector{T}, ds::T, fresh::Bool) where {T}
    for a in axes(X, 2), k in 1:3
        i = 3 * (a - 1) + k
        run.s[i] = X[k, a] - run.X[k, a]
        run.y[i] = G[k, a] - run.G[k, a]
    end
    fresh || bofill_update!(run.H, run.pws, run.s, run.y)
    copyto!(run.X, X)
    copyto!(run.G, G)
    return irc_quadratic_step!(X, run.ws, run.H, G, masses, ds)
end
