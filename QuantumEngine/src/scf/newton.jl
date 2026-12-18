# The second-order iteration of an unrestricted Hartree–Fock run: truncated Newton steps on the
# orbital rotations, from the orbital gradient and the Hessian products of `orbital_hessian_product!`.

# Whether the next iteration of `st` is a Newton step: `newton_below` is positive and an iteration
# so far had a commutator norm below it. The switch is never undone.
_newton_due(::SCFState) = false
function _newton_due(st::SCFState{T, UnrestrictedReference, 2}) where {T}
    below = st.options.newton_below
    iszero(below) && return false
    for r in st.history
        r.commutator < below && return true
    end
    return false
end

# `newton_below` is defined for the unrestricted Hartree–Fock run without fractional occupations: the
# Hessian products are those of the Hartree–Fock energy at occupations of 0 and 1.
_check_newton(::AbstractReference, ::AbstractMethod, o::SCFOptions) =
    iszero(o.newton_below) || throw(
    ArgumentError(@msg("scf: newton_below = $(Float64(o.newton_below)) needs an UnrestrictedReference with HartreeFock"))
)
function _check_newton(::UnrestrictedReference, ::HartreeFock, o::SCFOptions)
    (iszero(o.newton_below) || o.smearing === :none) ||
        throw(ArgumentError(@msg("scf: newton_below with smearing = :$(o.smearing) is not defined: the orbital rotations assume occupations of 0 and 1")))
    return nothing
end

# The orbital gradient `2 C_oᵀ F C_v` of each channel (`dE/dκ_ia` of the rotation `C exp(tX)`, the
# layout of `orbital_hessian_product!`) into `g`; `F` holds the Fock matrices of the workspace's density.
function _orbital_gradient!(g::Vector{T}, ws::StabilityWorkspace{T, N}, F::NTuple{N, Matrix{T}}) where {T, N}
    j = 1
    for σ in 1:N
        mul!(ws.W[σ], F[σ], ws.Co[σ])
        G = ws.Hκ[σ]
        mul!(G, transpose(ws.W[σ]), ws.Cv[σ], ws.scale, zero(T))
        for k in eachindex(G)
            g[j] = G[k]
            j += 1
        end
    end
    return g
end

# The largest rotation norm `‖κ‖₂` of a Newton step.
const NEWTON_RADIUS = 0.5

# The positive `τ` with `‖x + τ p‖₂ = radius`, for `‖x‖₂ < radius`.
function _boundary_step(x::Vector{T}, p::Vector{T}, radius::T) where {T}
    xp, pp, xx = dot(x, p), dot(p, p), dot(x, x)
    return (-xp + sqrt(xp * xp + pp * (radius * radius - xx))) / pp
end

# Preconditioned conjugate gradients on `H x = −g` from `x = 0`, truncated on a Euclidean ball in the
# manner of Steihaug (1983): stopped when
# `‖r‖ ≤ η ‖g‖` with the forcing term `η = min(½, √‖g‖)` (superlinear convergence of the outer
# iteration, Dembo, Eisenstat and Steihaug 1982), after `maxit` products, or on leaving the ball
# `‖x‖₂ ≤ NEWTON_RADIUS`: a step that would leave it, and a direction of negative curvature,
# end on the ball's boundary along the direction, so an indefinite Hessian gives a descent step; a
# direction of curvature within `√eps ‖p‖²` of zero ends the iteration with the preconditioned
# gradient step `p` (at most to the boundary). The
# preconditioner is the diagonal of the Fock term of the Hessian, `|d|` floored at `√eps`. `r`, `z`,
# `p` and `Hp` are scratch of the length of `g`. Returns the number of Hessian products.
function _newton_cg!(
        x::Vector{T}, r::Vector{T}, z::Vector{T}, p::Vector{T}, Hp::Vector{T}, ws::StabilityWorkspace{T},
        g::Vector{T}, maxit::Int,
    ) where {T}
    radius = T(NEWTON_RADIUS)
    d = ws.diagonal
    guard = sqrt(eps(T))
    gn = norm(g)
    target = min(T(1) / 2, sqrt(gn)) * gn
    for k in eachindex(g, x, r, z, p, d)
        x[k] = zero(T)
        r[k] = -g[k]
        z[k] = r[k] / max(abs(d[k]), guard)
        p[k] = z[k]
    end
    rz = dot(r, z)
    for it in 1:maxit
        orbital_hessian_product!(Hp, ws, p)
        curvature = dot(p, Hp)
        pp = dot(p, p)
        # Curvature within rounding of zero is a flat direction: the step is the preconditioned
        # gradient step `p` (at most to the boundary), whose size follows the gradient, so a rotation
        # among degenerate orbitals at a vanishing gradient does not move.
        if abs(curvature) <= guard * pp
            τ = min(one(T), _boundary_step(x, p, radius))
            for k in eachindex(x, p)
                x[k] += τ * p[k]
            end
            return it
        end
        α = rz / curvature
        if curvature < 0 || dot(x, x) + 2α * dot(x, p) + α * α * pp > radius * radius
            τ = _boundary_step(x, p, radius)
            for k in eachindex(x, p)
                x[k] += τ * p[k]
            end
            return it
        end
        for k in eachindex(x, r, p, Hp)
            x[k] += α * p[k]
            r[k] -= α * Hp[k]
        end
        norm(r) <= target && return it
        for k in eachindex(z, r, d)
            z[k] = r[k] / max(abs(d[k]), guard)
        end
        rznew = dot(r, z)
        β = rznew / rz
        rz = rznew
        for k in eachindex(p, z)
            p[k] = z[k] + β * p[k]
        end
    end
    return maxit
end

# The energy terms of the densities `P` whose Fock build returned `c`.
function _newton_components(st::SCFState{T}, P::NTuple{2, Matrix{T}}, c) where {T}
    return EnergyComponents{T}(
        _core_energy(P, st.H), c.coulomb, c.exchange, c.xc, c.hubbard, c.vdw, c.solvation, c.field, zero(T), st.Vnn,
    )
end

# The orbitals `C exp(α X)` of each channel.
_rotate(C::NTuple{N, Matrix{T}}, X::NTuple{N, Matrix{T}}, α::T) where {N, T} = map((Cσ, Xσ) -> Cσ * exp(α * Xσ), C, X)

# One Newton iteration of an unrestricted Hartree–Fock state, mutating it: the Fock matrices of the
# idempotent densities of the current orbitals, the orbital gradient `g`, the step `κ` of
# `_newton_cg!` on `H κ = −g`, and the orbitals `C exp(α X(κ))` for the largest `α` in 1, ½, ¼, … that
# lowers the energy by at least `1e-4 α g·κ` (plus the energy floor, the noise of the energy), at
# most 8 halvings. The record is that of `scf_step!`: the energy and commutator of the input
# densities, `dP` the largest density change of the step. Throws a `NumericalError` when no
# step length lowers the energy.
function _newton_iterate(st::SCFState{T, UnrestrictedReference, 2}) where {T}
    for σ in 1:2
        density!(st.Pnew[σ], st.C[σ], st.occ[σ], st.ws)
        copyto!(st.P[σ], st.Pnew[σ])
    end
    c = fock!(st.F, st.builder, st.P, st.C, st.occ)
    comps = _newton_components(st, st.P, c)
    energy = total(comps)
    dE = energy - st.energy_old
    err2 = _commutator!(st.err[1], st.F[1], st.P[1], st.S, st.FP, st.FPS) +
        _commutator!(st.err[2], st.F[2], st.P[2], st.S, st.FP, st.FPS)
    ws = _stability_workspace(st.builder, :uhf, st.F, st.C, st.occ)
    m = length(ws.diagonal)
    g, κ, r, z, p, Hp = ntuple(_ -> zeros(T, m), 6)
    _orbital_gradient!(g, ws, st.F)
    _newton_cg!(κ, r, z, p, Hp, ws, g, min(m, 200))
    X = _generators(st.C, st.occ, κ)
    slope = dot(g, κ)
    noise = energy_floor(T, energy)
    α = one(T)
    for _ in 0:8
        Ct = _rotate(st.C, X, α)
        for σ in 1:2
            density!(st.Pnew[σ], Ct[σ], st.occ[σ], st.ws)
        end
        ct = fock!(st.Fp, st.builder, st.Pnew, Ct, st.occ)
        if total(_newton_components(st, st.Pnew, ct)) <= energy + T(1.0e-4) * α * slope + noise
            dP = zero(T)
            for σ in 1:2
                for k in eachindex(st.P[σ], st.Pnew[σ])
                    dP = max(dP, abs(st.Pnew[σ][k] - st.P[σ][k]))
                end
                copyto!(st.C[σ], Ct[σ])
                copyto!(st.P[σ], st.Pnew[σ])
            end
            st.components = comps
            st.energy_old = energy
            st.entropy = zero(T)
            st.iter += 1
            return IterationRecord{T}(st.iter, energy, dE, sqrt(err2), dP, false)
        end
        α /= 2
    end
    throw(NumericalError(@msg("scf: no Newton step length lowers the energy: ‖g‖ = $(Float64(norm(g))), g·κ = $(Float64(slope))")))
end
