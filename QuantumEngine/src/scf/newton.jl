# The second-order iteration of an unrestricted or restricted open-shell Hartree–Fock run: truncated
# Newton steps on the orbital rotations, from the orbital gradient and the Hessian products of
# `orbital_hessian_product!`.

const NewtonReference = Union{UnrestrictedReference, RestrictedOpenReference}

# Whether the next iteration of `st` is a Newton step: `newton_below` is positive and an iteration
# so far had a commutator norm below it. The switch is never undone.
_newton_due(::SCFState) = false
function _newton_due(st::SCFState{T, <:NewtonReference, 2}) where {T}
    below = st.options.newton_below
    iszero(below) && return false
    for r in st.history
        r.commutator < below && return true
    end
    return false
end

# `newton_below` is defined for the unrestricted and restricted open-shell Hartree–Fock runs without
# fractional occupations: the Hessian products are those of the Hartree–Fock energy at occupations of
# 0 and 1.
_check_newton(::AbstractReference, ::AbstractMethod, o::SCFOptions) =
    iszero(o.newton_below) || throw(
    ArgumentError(
        @msg("scf: newton_below = $(Float64(o.newton_below)) needs an UnrestrictedReference or RestrictedOpenReference with HartreeFock")
    )
)
# The solvent's response to a change of the density is linear, so a solvated Hartree–Fock run has the same step.
_check_newton(ref::NewtonReference, m::WithSolvation{<:HartreeFock}, o::SCFOptions) = _check_newton(ref, m.method, o)
function _check_newton(::NewtonReference, ::HartreeFock, o::SCFOptions)
    (iszero(o.newton_below) || o.smearing === :none) ||
        throw(ArgumentError(@msg("scf: newton_below with smearing = :$(o.smearing) is not defined: the orbital rotations assume occupations of 0 and 1")))
    return nothing
end

# The orbital gradient `2 C_oᵀ F C_v` of each channel (`dE/dκ_ia` of the rotation `C exp(tX)`, the
# layout of `orbital_hessian_product!`) into `g`; `F` holds the Fock matrices of the workspace's density.
function _orbital_gradient!(g::Vector{T}, ws::StabilityWorkspace{T, N}, F::NTuple{N, Matrix{T}}) where {T, N}
    j = 1
    for σ in 1:N
        W = ws.response.W[σ]
        mul!(W, F[σ], ws.Co[σ])
        G = ws.Hκ[σ]
        mul!(G, transpose(W), ws.Cv[σ], ws.scale, zero(T))
        for k in eachindex(G)
            g[j] = G[k]
            j += 1
        end
    end
    return g
end

# The restricted open-shell gradient `2 Σ_σ (d_σp − d_σq) F̃_σ,pq` of each rotation pair, in the
# layout of its Hessian products; the Fock matrices in the orbital basis are the workspace's.
function _orbital_gradient!(g::Vector{T}, ws::ROHFStabilityWorkspace{T}, ::NTuple{2, Matrix{T}}) where {T}
    nc = ws.nc
    na = nc + ws.no
    n = na + ws.nv
    j = 1
    for (qs, ps) in (((nc + 1):na, 1:nc), ((na + 1):n, 1:nc), ((na + 1):n, (nc + 1):na))
        for q in qs, p in ps
            dα = (p <= na) - (q <= na)
            dβ = (p <= nc) - (q <= nc)
            g[j] = 2 * (dα * ws.Ft[1][p, q] + dβ * ws.Ft[2][p, q])
            j += 1
        end
    end
    return g
end

# The solvent responds to the density of either spin as the Coulomb matrix does, so its response is a part of J.
function _response_jk!(r::_RunResponse{T, 2}, ws::StabilityWorkspace{T, 2}, b::SolvationBuilder{T}) where {T}
    _response_jk!(r, ws, b.inner)
    isempty(b.pcm) && return nothing
    pcm, pws = b.pcm[1], b.ws[1]
    for σ in 1:2
        fill!(b.G, zero(T))
        solvation_response!(b.G, pcm, b.bs, r.D[σ], pws)
        _accumulate!(r.J[σ], b.G)
    end
    return nothing
end

# The workspace of the Hessian products at the orbitals of `st`, whose density has the Fock matrices `st.F`.
_newton_workspace(st::SCFState{T, UnrestrictedReference, 2}) where {T} =
    _stability_workspace(_newton_response(st), :uhf, st.F, st.C, st.occ)
function _newton_workspace(st::SCFState{T, RestrictedOpenReference, 2}) where {T}
    u = _stability_workspace(_newton_response(st), :rohf, st.F, st.C, st.occ)
    return _rohf_workspace(u, st.F, st.C[1], st.n_alpha, st.n_beta)
end
function _newton_response(st::SCFState)
    n = size(st.C[1], 1)
    no = map(occ -> count(!iszero, occ), st.occ)
    return _RunResponse(st.builder, n, no, map(o -> size(st.C[1], 2) - o, no))
end

# The generators of the rotation `κ`: one per channel, or the one shared by both channels of a
# restricted open-shell state.
_newton_generators(st::SCFState{T, UnrestrictedReference, 2}, ::StabilityWorkspace, κ::Vector{T}) where {T} =
    _generators(st.C, st.occ, κ)
function _newton_generators(st::SCFState{T, RestrictedOpenReference, 2}, ws::ROHFStabilityWorkspace{T}, κ::Vector{T}) where {T}
    return _rohf_rotation!(similar(st.C[1]), κ, ws.nc, ws.nc + ws.no)
end

# The commutator of the densities of `st` into its error matrices, and its squared norm: `FPS − SPF`
# per channel, or the gradient of the effective Fock matrix (left in `st.FR`, which the result
# diagonalizes) for a restricted open-shell state.
function _newton_commutator!(st::SCFState{T, UnrestrictedReference, 2}) where {T}
    return _commutator!(st.err[1], st.F[1], st.P[1], st.S, st.FP, st.FPS) +
        _commutator!(st.err[2], st.F[2], st.P[2], st.S, st.FP, st.FPS)
end
function _newton_commutator!(st::SCFState{T, RestrictedOpenReference, 2}) where {T}
    nc, no = st.n_beta, st.n_alpha - st.n_beta
    mul!(st.SC, st.S, st.C[1])
    rohf_fock!(st.FR, st.R, st.F[1], st.F[2], st.C[1], st.SC, nc, no, st.options.rohf_canonicalization, st.ws)
    rohf_gradient!(st.err[1], st.R, nc, no)
    return _sum_squares(st.err[1])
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
        x::Vector{T}, r::Vector{T}, z::Vector{T}, p::Vector{T}, Hp::Vector{T}, ws::AnyStabilityWorkspace{T},
        g::Vector{T}, maxit::Int,
    ) where {T}
    radius = T(NEWTON_RADIUS)
    d = ws.diagonal
    guard = sqrt(eps(T))
    gn = norm(g)
    target = min(T(1) / 2, sqrt(gn)) * gn
    # Base's `eachindex` of six arrays reports a mismatch through a splatted call that juliac --trim
    # cannot verify, so the arrays are checked in two shorter calls. `eachindex(g, p, d)` is called
    # only for its length check.
    eachindex(g, p, d)
    for k in eachindex(g, x, r, z)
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
# One generator for both channels, which share their orbitals: the rotated set is formed once.
function _rotate(C::NTuple{2, Matrix{T}}, X::Matrix{T}, α::T) where {T}
    Ct = C[1] * exp(α * X)
    return (Ct, Ct)
end

# One Newton iteration of an unrestricted or restricted open-shell Hartree–Fock state, mutating it: the Fock matrices of the
# idempotent densities of the current orbitals, the orbital gradient `g`, the step `κ` of
# `_newton_cg!` on `H κ = −g`, and the orbitals `C exp(α X(κ))` for the largest `α` in 1, ½, ¼, … that
# lowers the energy by at least `1e-4 α g·κ` (plus the energy floor, the noise of the energy), at
# most 8 halvings. The record is that of `scf_step!`: the energy and commutator of the input
# densities, `dP` the largest density change of the step. Throws a `NumericalError` when no
# step length lowers the energy.
function _newton_iterate(st::SCFState{T, <:NewtonReference, 2}) where {T}
    for σ in 1:2
        density!(st.Pnew[σ], st.C[σ], st.occ[σ], st.ws)
        copyto!(st.P[σ], st.Pnew[σ])
    end
    c = fock!(st.F, st.builder, st.P, st.C, st.occ)
    comps = _newton_components(st, st.P, c)
    energy = total(comps)
    dE = energy - st.energy_old
    err2 = _newton_commutator!(st)
    ws = _newton_workspace(st)
    m = length(ws.diagonal)
    g, κ, r, z, p, Hp = ntuple(_ -> zeros(T, m), 6)
    _orbital_gradient!(g, ws, st.F)
    _newton_cg!(κ, r, z, p, Hp, ws, g, min(m, 200))
    X = _newton_generators(st, ws, κ)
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
