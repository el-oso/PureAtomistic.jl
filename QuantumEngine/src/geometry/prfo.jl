"""
    PRFOWorkspace{T}(n)

The buffers of [`prfo_step!`](@ref) and [`bofill_update!`](@ref) for a space of dimension `n`: the
eigenvalues `b` and eigenvectors `V` of the Hessian, the gradient `F` in the eigenbasis, the step
`c` in the eigenbasis, the vector `ξ` of the Hessian update, and the two shifts `shifts = (λ_p, λ_n)`
of the last step. Throws an `ArgumentError` for `n < 0`.
"""
struct PRFOWorkspace{T <: AbstractFloat}
    b::Vector{T}
    V::Matrix{T}
    F::Vector{T}
    c::Vector{T}
    ξ::Vector{T}
    shifts::Vector{T}
    function PRFOWorkspace{T}(n) where {T}
        n >= 0 || throw(ArgumentError(@msg("geometry: the P-RFO workspace needs a dimension of at least 0, got $(n)")))
        return new{T}(zeros(T, n), zeros(T, n, n), zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, 2))
    end
end

# The iterations that bound the root search of the minimized-mode shift; bisection alone halves the
# bracket each iteration, so the bound is never reached.
const PRFO_MAX_ROOT_ITERATIONS = 2000

# The shift `λ_n` of the minimized modes, the lowest root of `λ = Σ_{i≠p} F_i² / (λ − b_i)` (the lowest
# eigenvalue of their bordered matrix), as `(λ_n, δ, b_min)` with `δ = b_min − λ_n` and `b_min` the
# lowest minimized eigenvalue. The root is solved for the offset `δ`, in `[max(b_min, 0), max(b_min, 0) + ‖F‖]`,
# because near a pole `λ_n` rounds to `b_min` and the denominators `b_i − λ_n = (b_i − b_min) + δ` must keep
# the offset. `b_min − δ + Σ F_i² / ((b_i − b_min) + δ)` is decreasing and convex in `δ`, so Newton steps
# stay in a bracket kept by bisection. Without minimized modes the result is zero.
function _minimized_shift(b::AbstractVector{T}, F, p::Int) where {T}
    bmin = T(Inf)
    f2 = zero(T)
    for i in eachindex(b)
        i == p && continue
        bmin = min(bmin, b[i])
        f2 += F[i]^2
    end
    isinf(bmin) && return (zero(T), zero(T), zero(T))
    lo = max(bmin, zero(T))
    iszero(f2) && return (bmin - lo, lo, bmin)
    hi = lo + sqrt(f2)
    δ = (lo + hi) / 2
    for _ in 1:PRFO_MAX_ROOT_ITERATIONS
        f = bmin - δ
        df = -one(T)
        for i in eachindex(b)
            (i == p || iszero(F[i])) && continue
            d = (b[i] - bmin) + δ
            f += F[i]^2 / d
            df -= (F[i] / d)^2
        end
        f == 0 && return (bmin - δ, δ, bmin)
        if !isfinite(f) || f > 0
            lo = δ
        else
            hi = δ
        end
        new = δ - f / df
        (lo < new < hi) || (new = (lo + hi) / 2)
        (new == δ || abs(new - δ) <= 2 * eps(T) * abs(new)) && return (bmin - new, new, bmin)
        δ = new
    end
    throw(ErrorException(@msg("geometry: the P-RFO shift of the minimized modes did not converge")))
end

# The floor `τ_F = PRFO_FORCE_FACTOR eps(T)` (Ha/bohr) of a gradient component in the eigenbasis: a component
# at most this is rounding of a component that is zero. The gradient of an SCF evaluator sums terms of
# order 1 Ha/bohr (nuclear attraction, Pulay and overlap-derivative contributions) that cancel to the net
# force, so the rounding of a component is a few eps whatever its size, and it does not scale with `‖F‖`;
# it does not scale with the SCF tolerance either, because a symmetric density keeps the symmetry to
# rounding. Measured on C2v water with the input-path RHF gradient at the default SCF tolerance (O–H 1.2 Å,
# 104.5°; STO-3G and 6-31G, 1 and 4 workers), the components that C2v makes zero were at most 6 eps
# (STO-3G) and 13 eps (6-31G) in Float64; on symmetric quartic models at most 0.87 eps (Float64) and
# 0.22 eps (Float32), and 0.04 eps on H3 UHF/STO-3G at collinear geometries. The factor leaves a margin
# of 2.5 over the largest.
const PRFO_FORCE_FACTOR = 32

_force_floor(::Type{T}) where {T} = PRFO_FORCE_FACTOR * eps(T)

"""
    prfo_step!(h, ws::PRFOWorkspace, b, V, g, followed, trust; kick = false) -> (h, predicted)

The partitioned rational-function step in the eigenbasis of a Hessian with eigenvalues `b` and
eigenvectors `V` (columns), for the gradient `g` and the followed mode `followed`, scaled to the
length `trust` when longer (the kick component included, so the direction of the step is kept). With `F = Vᵀ g` and `p = followed`, the followed mode is maximized with
the shift `λ_p = (b_p + √(b_p² + 4F_p²))/2` (evaluated without cancellation) and the step
`F_p⁻¹ λ_p`, equal to `−F_p / (b_p − λ_p)`; the other modes are minimized with the shift `λ_n`, the
lowest eigenvalue of their bordered matrix, and the steps `−F_i / (b_i − λ_n)`, with `b_i − λ_n` formed from the offset of `λ_n` below the lowest minimized eigenvalue so that `λ_n` close to a pole keeps its accuracy. The shifts are left
in `ws.shifts`. When `|F_p| ≤ τ_F = 32 eps(T)` (the rounding level, in Ha/bohr, of a
component that the gradient does not have) the followed mode takes no step, except with `kick = true`, where the step is
`+trust` along the followed eigenvector with its largest-magnitude component positive. `predicted` is the change `Fᵀc + ½ Σ b_i c_i²` of the quadratic model, with `c` the step in
the eigenbasis. Throws a `DimensionMismatch` for arrays that do not match `ws` and an `ArgumentError`
for `followed` outside `1:length(b)`, a `trust` that is not positive or a gradient or eigenvectors that are not finite.
"""
function prfo_step!(h, ws::PRFOWorkspace{T}, b, V, g, followed::Int, trust; kick::Bool = false) where {T}
    Base.require_one_based_indexing(h, b, V, g)
    n = length(ws.b)
    (length(h) == n && length(b) == n && length(g) == n && size(V) == (n, n)) ||
        throw(DimensionMismatch(@msg("geometry: the P-RFO step needs h, b and g of length $(n) and V of size $(n) × $(n), got $(length(h)), $(length(b)), $(length(g)) and $(size(V, 1)) × $(size(V, 2))")))
    1 <= followed <= n || throw(ArgumentError(@msg("geometry: the followed mode must lie in 1:$(n), got $(followed)")))
    tr = convert(T, trust)
    tr > 0 || throw(ArgumentError(@msg("geometry: the trust radius must be positive, got $(Float64(tr))")))
    F, c = ws.F, ws.c
    for i in 1:n
        s = zero(T)
        for j in 1:n
            s += V[j, i] * g[j]
        end
        F[i] = s
    end
    all(isfinite, F) || throw(ArgumentError(@msg("geometry: the P-RFO gradient and eigenvectors must be finite")))
    p = followed
    Fp, bp = F[p], b[p]
    λp = zero(T)
    active = abs(Fp) > _force_floor(T)
    if active
        r = sqrt(bp^2 + 4 * Fp^2)
        λp = bp >= 0 ? (bp + r) / 2 : 2 * Fp^2 / (r - bp)
    end
    λn, δ, bmin = _minimized_shift(b, F, p)
    ws.shifts[1] = λp
    ws.shifts[2] = λn
    for i in 1:n
        c[i] = (i == p || iszero(F[i])) ? zero(T) : -F[i] / max((b[i] - bmin) + δ, floatmin(T))
    end
    if active
        c[p] = λp / Fp
    elseif kick
        vmax, sgn = zero(T), one(T)
        for j in 1:n
            if abs(V[j, p]) > vmax
                vmax = abs(V[j, p])
                sgn = sign(V[j, p])
            end
        end
        c[p] = sgn * tr
    end
    # Scaled by the largest component so that the squares cannot overflow.
    cmax = zero(T)
    for i in 1:n
        cmax = max(cmax, abs(c[i]))
    end
    len = zero(T)
    if !iszero(cmax)
        for i in 1:n
            len += (c[i] / cmax)^2
        end
        len = cmax * sqrt(len)
    end
    if len > tr
        scale = tr / len
        for i in 1:n
            c[i] *= scale
        end
    end
    predicted = zero(T)
    for i in 1:n
        predicted += F[i] * c[i] + b[i] * c[i]^2 / 2
    end
    for j in 1:n
        s = zero(T)
        for i in 1:n
            s += V[j, i] * c[i]
        end
        h[j] = s
    end
    return h, predicted
end

"""
    bofill_update!(H, ws::PRFOWorkspace, s, y) -> H

Bofill's update of the symmetric Hessian `H` for the step `s` and the gradient change `y`: with
`ξ = y − H s` and `φ = (ξᵀs)² / ((ξᵀξ)(sᵀs))`, `H` becomes `H + φ ΔH_SR1 + (1 − φ) ΔH_PSB` with
`ΔH_SR1 = ξξᵀ / ξᵀs` and `ΔH_PSB = (ξsᵀ + sξᵀ)/(sᵀs) − (sᵀξ) ssᵀ/(sᵀs)²`, the SR1 term written
without the division by `ξᵀs`. Both terms satisfy the secant condition `H s = y`. `H` is left
unchanged when `ξ = 0` or `s = 0`. A symmetric `H` stays exactly symmetric. Throws a `DimensionMismatch`
for arrays that do not match `ws`.
"""
function bofill_update!(H, ws::PRFOWorkspace{T}, s, y) where {T}
    Base.require_one_based_indexing(H, s, y)
    n = length(ws.b)
    (size(H) == (n, n) && length(s) == n && length(y) == n) ||
        throw(DimensionMismatch(@msg("geometry: the Bofill update needs H of size $(n) × $(n) and s and y of length $(n), got $(size(H, 1)) × $(size(H, 2)), $(length(s)) and $(length(y))")))
    ξ = ws.ξ
    ξξ = ξs = ss = zero(T)
    for i in 1:n
        v = y[i]
        for j in 1:n
            v -= H[i, j] * s[j]
        end
        ξ[i] = v
        ξξ += v^2
        ξs += v * s[i]
        ss += s[i]^2
    end
    (iszero(ξξ) || iszero(ss)) && return H
    φ = min((ξs / ξξ) * (ξs / ss), one(T))
    csr1 = (ξs / ξξ) / ss
    cpsb = (1 - φ) / ss
    cpss = cpsb * ξs / ss
    for j in 1:n, i in 1:n
        H[i, j] += csr1 * (ξ[i] * ξ[j]) + cpsb * (ξ[i] * s[j] + s[i] * ξ[j]) - cpss * (s[i] * s[j])
    end
    return H
end

# The trust radius after a step of length `steplen` whose actual change was `ratio` times the
# predicted change: halved when `ratio < 0.25` or `ratio > 2`; doubled up to `tmax` when `ratio` lies
# in (0.75, 1.25) and `steplen > 0.9 trust`; otherwise unchanged. Throws an `ArgumentError` for a ratio that is not finite.
function _trust_update(trust, ratio, steplen; tmax = oftype(trust, 3) / 10)
    isfinite(ratio) || throw(ArgumentError(@msg("geometry: the trust-radius ratio must be finite, got $(Float64(ratio))")))
    (ratio < oftype(trust, 1) / 4 || ratio > 2) && return trust / 2
    if ratio > oftype(trust, 3) / 4 && ratio < oftype(trust, 5) / 4 && steplen > oftype(trust, 9) / 10 * trust
        return min(2 * trust, tmax)
    end
    return trust
end
