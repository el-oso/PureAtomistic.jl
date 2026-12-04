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
# are independent sums.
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
        for i in eachindex(vk)
            x = vk[i]
            a0, a1, a2, a3 = c0[i], c1[i], c2[i], c3[i]
            pk[i] += a0 * v0 + a1 * v1 + a2 * v2 + a3 * v3
            s0 += a0 * x
            s1 += a1 * x
            s2 += a2 * x
            s3 += a3 * x
        end
        p[j] += s0
        p[j1] += s1
        p[j2] += s2
        p[j3] += s3
    end
    return nothing
end

# `ws.A` overwritten by Q = H₁ H₂ ⋯ H₍ₙ₋₂₎, accumulated from the last reflector to the first. Before
# H_k is applied, row and column k + 1 of the trailing block are set to those of the identity; the
# reflector's vector, in column k, lies outside the block.
function _accumulate_reflectors!(ws::EigenWorkspace{T}) where {T}
    n, a, tau = ws.n, ws.A, ws.tau
    a[n, n] = one(T)
    for k in (n - 2):-1:0
        a[k + 1, k + 1] = one(T)
        for i in (k + 2):n
            a[i, k + 1] = zero(T)
            a[k + 1, i] = zero(T)
        end
        (k >= 1 && !iszero(tau[k])) || continue
        β = tau[k]
        vk = view(a, (k + 1):n, k)
        # The first (n − k) mod 4 columns one at a time, then four per pass, whose four dot products
        # are independent sums; the last pass ends at column n.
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
    end
    return nothing
end

# The implicit QL iteration on the tridiagonal `ws.d`, `ws.e`. Each step's plane rotations are
# stored (cosines in `ws.tau`, free once the reflectors are accumulated, sines in `ws.λ`) and then
# applied to the columns of `ws.A` in one pass. `e[m]` is negligible when
# `|e[m]| ≤ eps(T) (|d[m]| + |d[m+1]|)`.
function _ql!(ws::EigenWorkspace{T}) where {T}
    n, d, e, z, cs, sn = ws.n, ws.d, ws.e, ws.A, ws.tau, ws.λ
    maxsteps = 30 * n
    steps = 0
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
            _rotate_columns!(z, cs, sn, last, m - 1)
            last == l || continue
            d[l] -= p
            e[l] = g
            e[m] = zero(T)
        end
    end
    return nothing
end

# The rotations i = hi, hi − 1, …, lo in that order, rotation i acting on columns i and i + 1 of
# `z` with cosine `cs[i]` and sine `sn[i]`. Four consecutive rotations share one pass over the rows,
# which loads and stores each of their five columns once. The columns are taken as views, so the
# column bounds are checked once per pass and the row loop vectorizes.
function _rotate_columns!(z::Matrix{T}, cs::Vector{T}, sn::Vector{T}, lo::Int, hi::Int) where {T}
    i = hi
    while i - 3 >= lo
        c1, c2, c3, c4 = cs[i], cs[i - 1], cs[i - 2], cs[i - 3]
        s1, s2, s3, s4 = sn[i], sn[i - 1], sn[i - 2], sn[i - 3]
        z0, z1, z2, z3, z4 = view(z, :, i + 1), view(z, :, i), view(z, :, i - 1), view(z, :, i - 2), view(z, :, i - 3)
        for k in axes(z, 1)
            t = z0[k]
            x = z1[k]
            z0[k] = muladd(s1, x, c1 * t)
            t = muladd(c1, x, -s1 * t)
            x = z2[k]
            z1[k] = muladd(s2, x, c2 * t)
            t = muladd(c2, x, -s2 * t)
            x = z3[k]
            z2[k] = muladd(s3, x, c3 * t)
            t = muladd(c3, x, -s3 * t)
            x = z4[k]
            z3[k] = muladd(s4, x, c4 * t)
            z4[k] = muladd(c4, x, -s4 * t)
        end
        i -= 4
    end
    while i >= lo
        c, s = cs[i], sn[i]
        z0, z1 = view(z, :, i + 1), view(z, :, i)
        for k in axes(z, 1)
            x, t = z1[k], z0[k]
            z0[k] = muladd(s, x, c * t)
            z1[k] = muladd(c, x, -s * t)
        end
        i -= 1
    end
    return nothing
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
