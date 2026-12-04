"""
    EigenWorkspace{T}(n::Int)

The buffers of [`symmetric_eigen!`](@ref) for `n×n` matrices of element type `T`: the diagonal
`d`, the off-diagonal `e` and the Householder scalars `tau` of the tridiagonal reduction, three
`n×n` matrices `A`, `B` and `V`, an `n`-vector `λ`, and the count `nfloored`, which starts at 0.
`A` holds the solver's matrix during a call, and `tau` and `λ` serve it as scratch vectors; `B`
is not used by the solver, so a caller may hold the input matrix there. `λ` and `V` may be
passed as the outputs.
"""
mutable struct EigenWorkspace{T}
    const n::Int
    const d::Vector{T}
    const e::Vector{T}
    const tau::Vector{T}
    const A::Matrix{T}
    const B::Matrix{T}
    const V::Matrix{T}
    const λ::Vector{T}
    nfloored::Int
    function EigenWorkspace{T}(n::Int) where {T}
        n >= 0 || throw(ArgumentError(@msg("scf: EigenWorkspace needs n ≥ 0, got $(n)")))
        return new{T}(
            n, zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n, n), zeros(T, n, n), zeros(T, n, n),
            zeros(T, n), 0,
        )
    end
end

"""
    symmetric_eigen!(λ, V, A, ws::EigenWorkspace{T}) -> λ

The eigenvalues of the symmetric matrix `A`, ascending, into `λ`, and orthonormal eigenvectors
into the columns of `V`. Only the lower triangle of `A` is read, and `A` is not modified; every
array is indexed through its axes. Equal eigenvalues keep the order in which the solver finds
them. `λ` and `V` may be `ws.λ` and `ws.V`. Allocates nothing.

Throws a `DimensionMismatch` when `λ`, `V` or `A` does not have `ws.n` rows and columns, and a
`NumericalError` when the QL iteration has not converged after `30 ws.n` steps (a non-finite
entry of `A` among the causes).
"""
function symmetric_eigen!(
        λ::AbstractVector{T}, V::AbstractMatrix{T}, A::AbstractMatrix{T}, ws::EigenWorkspace{T},
    ) where {T}
    n = ws.n
    length(λ) == n || throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs λ of length $(n), got $(length(λ))")))
    size(V) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs V of size ($(n), $(n)), got ($(size(V, 1)), $(size(V, 2)))")))
    size(A) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs A of size ($(n), $(n)), got ($(size(A, 1)), $(size(A, 2)))")))
    iszero(n) && return λ
    scale = _copy_lower_scaled!(ws.A, A)
    _tridiagonalize!(ws)
    _accumulate_reflectors!(ws)
    _ql!(ws)
    _sorted_copy!(λ, V, ws, scale)
    return λ
end

# Golub & Van Loan, Matrix Computations, 4th ed., §8.3 (the symmetric QR algorithm, in its QL form).

# The lower triangle of `A` into `W`, scaled by a power of two that brings the largest magnitude
# into [1, 2), so the sums of squares of the reflectors neither overflow nor underflow. Returns the
# inverse factor, by which the eigenvalues are scaled back; a power of two, so the scaling is exact.
function _copy_lower_scaled!(W::Matrix{T}, A::AbstractMatrix{T}) where {T}
    r0, c0 = first(axes(A, 1)) - 1, first(axes(A, 2)) - 1
    amax = zero(T)
    for j in axes(W, 2)
        for i in j:lastindex(W, 1)
            a = A[r0 + i, c0 + j]
            W[i, j] = a
            amax = max(amax, abs(a))
        end
    end
    # A zero or non-finite largest magnitude leaves the matrix as it is.
    (iszero(amax) || !isfinite(amax)) && return one(T)
    k = exponent(amax)
    s = ldexp(one(T), -k)
    for j in axes(W, 2)
        for i in j:lastindex(W, 1)
            W[i, j] *= s
        end
    end
    return ldexp(one(T), k)
end

# The lower triangle of `ws.A` reduced to the tridiagonal `ws.d`, `ws.e` by the reflectors
# `I − τ v vᵀ`, one per column k ≤ n − 2: `v` (with `v[k+1] = 1`) is stored below the diagonal of
# column k of `ws.A` and `τ` in `ws.tau[k]`. `ws.λ` holds the vector `p = τ A v`, then `w`.
function _tridiagonalize!(ws::EigenWorkspace{T}) where {T}
    n, a, d, e, tau, p = ws.n, ws.A, ws.d, ws.e, ws.tau, ws.λ
    for k in 1:(n - 2)
        x1 = a[k + 1, k]
        σ = zero(T)
        for i in (k + 2):n
            σ += a[i, k]^2
        end
        if iszero(σ)
            tau[k] = zero(T)
            e[k] = x1
            continue
        end
        μ = sqrt(x1^2 + σ)
        v1 = x1 <= 0 ? x1 - μ : -σ / (x1 + μ)
        β = 2 * v1^2 / (σ + v1^2)
        a[k + 1, k] = one(T)
        for i in (k + 2):n
            a[i, k] /= v1
        end
        tau[k] = β
        e[k] = μ
        _lower_symv!(p, a, k)
        pv = zero(T)
        for i in (k + 1):n
            p[i] *= β
            pv += p[i] * a[i, k]
        end
        # w = p − (β pᵀv / 2) v, then A₂₂ ← A₂₂ − v wᵀ − w vᵀ on the lower triangle.
        c = β * pv / 2
        for i in (k + 1):n
            p[i] -= c * a[i, k]
        end
        for j in (k + 1):n
            vj, wj = a[j, k], p[j]
            aj, vk, pj = view(a, j:n, j), view(a, j:n, k), view(p, j:n)
            for i in eachindex(aj)
                aj[i] -= vk[i] * wj + pj[i] * vj
            end
        end
    end
    for k in 1:n
        d[k] = a[k, k]
    end
    n >= 2 && (e[n - 1] = a[n, n - 1])
    e[n] = zero(T)
    return nothing
end

# `p[k+1:n] = A₂₂ v`, with A₂₂ the lower triangle of `a[k+1:n, k+1:n]` and `v = a[k+1:n, k]`. Column
# j adds `a[i, j] v[j]` to `p[i]` below the diagonal and its dot product with `v` to `p[j]`. The
# first (n − k) mod 4 columns are taken one at a time, then four per pass, whose four dot products
# are independent sums. A pass takes the rows two at a time, with a separate sum for each row
# parity: the compiler does not reorder a floating-point sum, so the two-row step is what lets it
# use vector instructions for the dot products.
function _lower_symv!(p::Vector{T}, a::Matrix{T}, k::Int) where {T}
    n = size(a, 1)
    for i in (k + 1):n
        p[i] = zero(T)
    end
    for j in (k + 1):(k + (n - k) % 4)
        vj = a[j, k]
        s = a[j, j] * vj
        for i in (j + 1):n
            aij = a[i, j]
            p[i] += aij * vj
            s += aij * a[i, k]
        end
        p[j] += s
    end
    for j in (k + 1 + (n - k) % 4):4:n
        j1, j2, j3 = j + 1, j + 2, j + 3
        v0, v1, v2, v3 = a[j, k], a[j1, k], a[j2, k], a[j3, k]
        # The lower triangle of the 4×4 diagonal block.
        s0 = a[j, j] * v0 + a[j1, j] * v1 + a[j2, j] * v2 + a[j3, j] * v3
        s1 = a[j1, j1] * v1 + a[j2, j1] * v2 + a[j3, j1] * v3
        s2 = a[j2, j2] * v2 + a[j3, j2] * v3
        s3 = a[j3, j3] * v3
        p[j1] += a[j1, j] * v0
        p[j2] += a[j2, j] * v0 + a[j2, j1] * v1
        p[j3] += a[j3, j] * v0 + a[j3, j1] * v1 + a[j3, j2] * v2
        c0, c1, c2, c3 = view(a, (j + 4):n, j), view(a, (j + 4):n, j1), view(a, (j + 4):n, j2), view(a, (j + 4):n, j3)
        vk, pk = view(a, (j + 4):n, k), view(p, (j + 4):n)
        t0, t1, t2, t3 = zero(T), zero(T), zero(T), zero(T)
        i = firstindex(vk)
        while i + 1 <= lastindex(vk)
            x, y = vk[i], vk[i + 1]
            a0, b0, a1, b1, a2, b2, a3, b3 = c0[i], c0[i + 1], c1[i], c1[i + 1], c2[i], c2[i + 1], c3[i], c3[i + 1]
            pa = muladd(a3, v3, muladd(a2, v2, muladd(a1, v1, muladd(a0, v0, pk[i]))))
            pb = muladd(b3, v3, muladd(b2, v2, muladd(b1, v1, muladd(b0, v0, pk[i + 1]))))
            s0, t0 = muladd(a0, x, s0), muladd(b0, y, t0)
            s1, t1 = muladd(a1, x, s1), muladd(b1, y, t1)
            s2, t2 = muladd(a2, x, s2), muladd(b2, y, t2)
            s3, t3 = muladd(a3, x, s3), muladd(b3, y, t3)
            pk[i], pk[i + 1] = pa, pb
            i += 2
        end
        if i <= lastindex(vk)
            x = vk[i]
            a0, a1, a2, a3 = c0[i], c1[i], c2[i], c3[i]
            pk[i] += a0 * v0 + a1 * v1 + a2 * v2 + a3 * v3
            s0 += a0 * x
            s1 += a1 * x
            s2 += a2 * x
            s3 += a3 * x
        end
        p[j] += s0 + t0
        p[j1] += s1 + t1
        p[j2] += s2 + t2
        p[j3] += s3 + t3
    end
    return nothing
end

# `ws.A` overwritten by Q = H₁ H₂ ⋯ H₍ₙ₋₂₎, accumulated from the last reflector to the first, two
# reflectors per pass over the trailing block. Before H_k is applied, row and column k + 1 of the
# trailing block are set to those of the identity. A reflector with τ = 0 (its column needed no
# reduction) is applied as the identity through its zero scalar, which multiplies a finite vector.
function _accumulate_reflectors!(ws::EigenWorkspace{T}) where {T}
    n, a, tau, w = ws.n, ws.A, ws.tau, ws.λ
    a[n, n] = one(T)
    k = n - 2
    while k >= 0
        _identity_column!(a, k + 1)
        if k >= 2
            _apply_reflector_pair!(a, tau, w, k)
            k -= 2
        else
            k == 1 && _apply_reflector!(a, view(a, 2:n, 1), tau[1], 1)
            k -= 1
        end
    end
    return nothing
end

# Column j of `a` set to e_j, and row j zero right of the diagonal.
function _identity_column!(a::Matrix{T}, j::Int) where {T}
    a[j, j] = one(T)
    for i in (j + 1):size(a, 1)
        a[i, j] = zero(T)
        a[j, i] = zero(T)
    end
    return nothing
end

# `I − β v vᵀ` applied to rows and columns k + 1:n of `a`, `v` holding rows k + 1:n. The first
# (n − k) mod 4 columns are taken one at a time, then four per pass, whose four dot products are
# independent sums; the last pass ends at column n.
function _apply_reflector!(a::Matrix{T}, vk::AbstractVector{T}, β::T, k::Int) where {T}
    n = size(a, 1)
    for j in (k + 1):(k + (n - k) % 4)
        qj = view(a, (k + 1):n, j)
        s = zero(T)
        for i in eachindex(vk)
            s += vk[i] * qj[i]
        end
        s *= β
        for i in eachindex(vk)
            qj[i] -= s * vk[i]
        end
    end
    for j in (k + 1 + (n - k) % 4):4:n
        q1, q2, q3, q4 = view(a, (k + 1):n, j), view(a, (k + 1):n, j + 1), view(a, (k + 1):n, j + 2), view(a, (k + 1):n, j + 3)
        s1, s2, s3, s4 = zero(T), zero(T), zero(T), zero(T)
        for i in eachindex(vk)
            x = vk[i]
            s1 += x * q1[i]
            s2 += x * q2[i]
            s3 += x * q3[i]
            s4 += x * q4[i]
        end
        s1, s2, s3, s4 = β * s1, β * s2, β * s3, β * s4
        for i in eachindex(vk)
            x = vk[i]
            q1[i] -= s1 * x
            q2[i] -= s2 * x
            q3[i] -= s3 * x
            q4[i] -= s4 * x
        end
    end
    return nothing
end

# H_{k−1} H_k applied to rows and columns k:n of `a`, whose row and column k + 1 are those of the
# identity. v_k is copied into `w` (with `w[k] = 0`) and column k then set to e_k. For each column
# q, with x = v_kᵀq, y = v_{k−1}ᵀq and γ = v_{k−1}ᵀv_k, the product is
# q − s v_k − t v_{k−1} with s = τ_k x and t = τ_{k−1} (y − γ s): both dot products come from one
# pass over q, and the update from a second. The first (n − k + 1) mod 4 columns are taken one at a
# time, then four per pass; a pass takes the rows two at a time, with a separate sum for each row
# parity, as in `_lower_symv!`.
function _apply_reflector_pair!(a::Matrix{T}, tau::Vector{T}, w::Vector{T}, k::Int) where {T}
    n = size(a, 1)
    β1, β2 = tau[k], tau[k - 1]
    w[k] = zero(T)
    for i in (k + 1):n
        w[i] = a[i, k]
    end
    _identity_column!(a, k)
    a[k, k - 1] = one(T)
    v1, v2 = view(w, k:n), view(a, k:n, k - 1)
    γ = zero(T)
    for i in eachindex(v1, v2)
        γ += v1[i] * v2[i]
    end
    for j in k:(k - 1 + (n - k + 1) % 4)
        q = view(a, k:n, j)
        x, y = zero(T), zero(T)
        for i in eachindex(v1)
            x += v1[i] * q[i]
            y += v2[i] * q[i]
        end
        s = β1 * x
        t = β2 * (y - γ * s)
        for i in eachindex(v1)
            q[i] -= s * v1[i] + t * v2[i]
        end
    end
    for j in (k + (n - k + 1) % 4):4:n
        q1, q2, q3, q4 = view(a, k:n, j), view(a, k:n, j + 1), view(a, k:n, j + 2), view(a, k:n, j + 3)
        x1, x2, x3, x4 = zero(T), zero(T), zero(T), zero(T)
        y1, y2, y3, y4 = zero(T), zero(T), zero(T), zero(T)
        xb1, xb2, xb3, xb4 = zero(T), zero(T), zero(T), zero(T)
        yb1, yb2, yb3, yb4 = zero(T), zero(T), zero(T), zero(T)
        i = firstindex(v1)
        while i + 1 <= lastindex(v1)
            u, v, ub, vb = v1[i], v2[i], v1[i + 1], v2[i + 1]
            c1, c2, c3, c4 = q1[i], q2[i], q3[i], q4[i]
            d1, d2, d3, d4 = q1[i + 1], q2[i + 1], q3[i + 1], q4[i + 1]
            x1, xb1 = muladd(u, c1, x1), muladd(ub, d1, xb1)
            x2, xb2 = muladd(u, c2, x2), muladd(ub, d2, xb2)
            x3, xb3 = muladd(u, c3, x3), muladd(ub, d3, xb3)
            x4, xb4 = muladd(u, c4, x4), muladd(ub, d4, xb4)
            y1, yb1 = muladd(v, c1, y1), muladd(vb, d1, yb1)
            y2, yb2 = muladd(v, c2, y2), muladd(vb, d2, yb2)
            y3, yb3 = muladd(v, c3, y3), muladd(vb, d3, yb3)
            y4, yb4 = muladd(v, c4, y4), muladd(vb, d4, yb4)
            i += 2
        end
        if i <= lastindex(v1)
            u, v = v1[i], v2[i]
            c1, c2, c3, c4 = q1[i], q2[i], q3[i], q4[i]
            x1, x2, x3, x4 = muladd(u, c1, x1), muladd(u, c2, x2), muladd(u, c3, x3), muladd(u, c4, x4)
            y1, y2, y3, y4 = muladd(v, c1, y1), muladd(v, c2, y2), muladd(v, c3, y3), muladd(v, c4, y4)
        end
        s1, s2, s3, s4 = β1 * (x1 + xb1), β1 * (x2 + xb2), β1 * (x3 + xb3), β1 * (x4 + xb4)
        t1, t2, t3, t4 = β2 * (y1 + yb1 - γ * s1), β2 * (y2 + yb2 - γ * s2), β2 * (y3 + yb3 - γ * s3), β2 * (y4 + yb4 - γ * s4)
        for i in eachindex(v1)
            u, v = v1[i], v2[i]
            q1[i] -= muladd(s1, u, t1 * v)
            q2[i] -= muladd(s2, u, t2 * v)
            q3[i] -= muladd(s3, u, t3 * v)
            q4[i] -= muladd(s4, u, t4 * v)
        end
    end
    return nothing
end

# The implicit QL iteration on the tridiagonal `ws.d`, `ws.e`. A step's plane rotations are stored
# (cosines in `ws.tau`, free once the reflectors are accumulated, sines in `ws.λ`) and applied to
# the columns of `ws.A` during the next step's recurrence, `[plo, phi]` being the rotations not yet
# applied: the recurrence is a chain of dependent square roots and divisions, and the column
# updates, which it does not read, fill the time the chain leaves idle. Before the recurrence
# overwrites rotation i, every pending rotation from i up is applied, so the rotations reach
# `ws.A` in the order they were made. `e[m]` is negligible when
# `|e[m]| ≤ eps(T) (|d[m]| + |d[m+1]|)`.
function _ql!(ws::EigenWorkspace{T}) where {T}
    n, d, e, z, cs, sn = ws.n, ws.d, ws.e, ws.A, ws.tau, ws.λ
    maxsteps = 30 * n
    steps = 0
    plo, phi = 1, 0
    for l in 1:n
        while true
            m = l
            while m < n
                abs(e[m]) <= eps(T) * (abs(d[m]) + abs(d[m + 1])) && break
                m += 1
            end
            m == l && break
            steps >= maxsteps &&
                throw(NumericalError(@msg("the symmetric eigensolver did not converge in $(maxsteps) sweeps")))
            steps += 1
            # The Wilkinson shift: the eigenvalue of the leading 2×2 block nearer to d[l].
            g = (d[l + 1] - d[l]) / (2 * e[l])
            r = hypot(g, one(T))
            g = d[m] - d[l] + e[l] / (g + copysign(r, g))
            s, c, p = one(T), one(T), zero(T)
            last = l
            for i in (m - 1):-1:l
                while phi >= max(i, plo)
                    phi = _rotate_columns!(z, cs, sn, plo, phi)
                end
                f, b = s * e[i], c * e[i]
                # r = √(f² + g²) directly when f² + g² is a normal number: the rounding error of each square,
                # normal or subnormal, is then at most eps(T)/2 times the sum. Otherwise, as for entries far
                # below the largest one, hypot avoids the underflow or overflow.
                h = f * f + g * g
                r = floatmin(T) <= h <= floatmax(T) ? sqrt(h) : hypot(f, g)
                e[i + 1] = r
                if iszero(r)
                    # An underflowed rotation splits the matrix at i + 1.
                    d[i + 1] -= p
                    e[m] = zero(T)
                    last = i + 1
                    break
                end
                s, c = f / r, g / r
                g = d[i + 1] - p
                r = (d[i] - g) * s + 2 * c * b
                p = s * r
                d[i + 1] = g + p
                g = c * r - b
                cs[i], sn[i] = c, s
            end
            while phi >= plo
                phi = _rotate_columns!(z, cs, sn, plo, phi)
            end
            plo, phi = last, m - 1
            last == l || continue
            d[l] -= p
            e[l] = g
            e[m] = zero(T)
        end
    end
    while phi >= plo
        phi = _rotate_columns!(z, cs, sn, plo, phi)
    end
    return nothing
end

# Rotations hi and hi − 1 (or hi alone when hi − 1 < lo), in that order, rotation i acting on columns
# i and i + 1 of `z` with cosine `cs[i]` and sine `sn[i]`; returns the next rotation to apply. Two
# rotations share one pass over the rows, which loads and stores each of their three columns once.
# The columns are taken as views, so the column bounds are checked once per pass and the row loop
# vectorizes.
function _rotate_columns!(z::Matrix{T}, cs::Vector{T}, sn::Vector{T}, lo::Int, hi::Int) where {T}
    i = hi
    if i - 1 >= lo
        c1, c2, s1, s2 = cs[i], cs[i - 1], sn[i], sn[i - 1]
        z0, z1, z2 = view(z, :, i + 1), view(z, :, i), view(z, :, i - 1)
        for k in axes(z, 1)
            t = z0[k]
            x = z1[k]
            z0[k] = muladd(s1, x, c1 * t)
            t = muladd(c1, x, -s1 * t)
            x = z2[k]
            z1[k] = muladd(s2, x, c2 * t)
            z2[k] = muladd(c2, x, -s2 * t)
        end
        return i - 2
    end
    c, s = cs[i], sn[i]
    z0, z1 = view(z, :, i + 1), view(z, :, i)
    for k in axes(z, 1)
        x, t = z1[k], z0[k]
        z0[k] = muladd(s, x, c * t)
        z1[k] = muladd(c, x, -s * t)
    end
    return i - 1
end

# The eigenpairs into `λ` and `V` in ascending order of eigenvalue, equal eigenvalues in the
# order of their index: pair i goes to position 1 + #{j : d[j] < d[i], or d[j] == d[i] and j < i}.
function _sorted_copy!(λ::AbstractVector{T}, V::AbstractMatrix{T}, ws::EigenWorkspace{T}, scale::T) where {T}
    n, d, z = ws.n, ws.d, ws.A
    l0 = firstindex(λ) - 1
    r0, c0 = first(axes(V, 1)) - 1, first(axes(V, 2)) - 1
    for i in 1:n
        di = d[i]
        rank = 0
        for j in 1:n
            dj = d[j]
            rank += (dj < di) | ((dj == di) & (j < i))
        end
        λ[l0 + rank + 1] = di * scale
        for k in 1:n
            V[r0 + k, c0 + rank + 1] = z[k, i]
        end
    end
    return nothing
end
