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

Throws a `DimensionMismatch` when `λ`, `V` or `A` does not have `ws.n` rows and columns, a
`NumericalError` before any work when the lower triangle of `A` has a non-finite entry, and a
`NumericalError` when the QL iteration has not converged after `30 ws.n` steps.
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

# A first-order Taylor matrix `A = A₀ + Σ_j t_j A_j` (every variable stored): the eigenpairs of `A₀`
# by the solver above, and their first-order parts by first-order perturbation theory,
# `∂λ_k/∂t_j = (Vᵀ A_j V)_kk` and `∂v_k/∂t_j = Σ_{i ≠ k} v_i (Vᵀ A_j V)_ik / (λ_k − λ_i)`. The solver
# itself is not differentiated: an off-diagonal entry that is zero by symmetry in `A₀` but not in
# `A_j` deflates in the QL iteration on its value, and the coupling it carries in `A_j` is lost.
# Pairs whose eigenvalues differ by at most `1e3 eps |λ|_max` are treated as degenerate and get no
# mixing: a rotation within a degenerate set leaves every function of the set (a density over
# occupied orbitals) unchanged only when `(Vᵀ A_j V)` vanishes between its members.
function symmetric_eigen!(
        λ::AbstractVector{S}, V::AbstractMatrix{S}, A::AbstractMatrix{S}, ws::EigenWorkspace{S},
    ) where {N, M, F <: AbstractFloat, L, S <: Taylor{N, 1, M, F, L}}
    M == (1 << N) - 1 || throw(ArgumentError(@msg("scf: symmetric_eigen! on Taylor numbers needs every variable stored")))
    n = ws.n
    length(λ) == n || throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs λ of length $(n), got $(length(λ))")))
    size(V) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs V of size ($(n), $(n)), got ($(size(V, 1)), $(size(V, 2)))")))
    size(A) == (n, n) ||
        throw(DimensionMismatch(@msg("scf: symmetric_eigen! needs A of size ($(n), $(n)), got ($(size(A, 1)), $(size(A, 2)))")))
    iszero(n) && return λ
    r0, c0 = first(axes(A, 1)) - 1, first(axes(A, 2)) - 1
    A0 = Matrix{F}(undef, n, n)
    for j in 1:n, i in 1:n
        A0[i, j] = value(A[r0 + max(i, j), c0 + min(i, j)])
    end
    λ0, V0 = Vector{F}(undef, n), Matrix{F}(undef, n, n)
    symmetric_eigen!(λ0, V0, A0, EigenWorkspace{F}(n))
    tol = 1000 * eps(F) * max(abs(λ0[1]), abs(λ0[n]))
    dλ, dV = zeros(F, n, N), zeros(F, n, n, N)
    Aj, B = Matrix{F}(undef, n, n), Matrix{F}(undef, n, n)
    for v in 1:N
        for j in 1:n, i in 1:n
            Aj[i, j] = A[r0 + max(i, j), c0 + min(i, j)].c[v + 1]
        end
        B .= transpose(V0) * Aj * V0
        for k in 1:n
            dλ[k, v] = B[k, k]
            for i in 1:n
                (i == k || abs(λ0[k] - λ0[i]) <= tol) && continue
                c = B[i, k] / (λ0[k] - λ0[i])
                for p in 1:n
                    dV[p, k, v] += V0[p, i] * c
                end
            end
        end
    end
    l0 = firstindex(λ) - 1
    vr, vc = first(axes(V, 1)) - 1, first(axes(V, 2)) - 1
    for k in 1:n
        λ[l0 + k] = S(ntuple(q -> q == 1 ? λ0[k] : dλ[k, q - 1], Val(L)))
        for p in 1:n
            V[vr + p, vc + k] = S(ntuple(q -> q == 1 ? V0[p, k] : dV[p, k, q - 1], Val(L)))
        end
    end
    return λ
end

# The floating-point type of the values of `T` (`T` itself, or the coefficient type of a Taylor
# number), the value of `x`, and 2^k in that type. The scalings by powers of two and the thresholds
# of the solver act on values: a power of two is a constant, so scaling by it is exact in every
# coefficient of a Taylor number.
_value_type(::Type{T}) where {T <: AbstractFloat} = T
_value_type(::Type{<:Taylor{N, K, M, V}}) where {N, K, M, V} = V
_value(x::AbstractFloat) = x
_value(x::Taylor) = value(x)
_pow2(::Type{T}, k::Int) where {T} = ldexp(one(_value_type(T)), k)
# √(g² + 1) without overflow: `hypot` for a float; for a Taylor number, whose `hypot` needs `eps` of
# its type, the same value through `|g| √(1 + g⁻²)` when `|g| > 1`.
_hypot1(g::AbstractFloat) = hypot(g, one(g))
_hypot1(g::Taylor) = abs(value(g)) > 1 ? abs(g) * sqrt(one(g) + inv(g)^2) : sqrt(g * g + one(g))

# Golub & Van Loan, Matrix Computations, 4th ed., §8.3 (the symmetric QR algorithm, in its QL form).

# The lower triangle of `A` into both triangles of `W`, scaled by a power of two that brings the
# largest magnitude into [1, 2), so the sums of squares of the reflectors neither overflow nor
# underflow. Returns the inverse factor, by which the eigenvalues are scaled back; a power of two, so
# the scaling is exact. Throws a `NumericalError` when an entry is not finite.
function _copy_lower_scaled!(W::Matrix{T}, A::AbstractMatrix{T}) where {T}
    r0, c0 = first(axes(A, 1)) - 1, first(axes(A, 2)) - 1
    # The largest magnitude by comparison and finiteness by a separate flag: `max`, which also
    # orders NaN and signed zeros, is several times slower per entry on x86.
    amax, finite = zero(T), true
    for j in axes(W, 2)
        for i in j:lastindex(W, 1)
            a = A[r0 + i, c0 + j]
            W[i, j] = a
            finite &= isfinite(a)
            amax = ifelse(abs(a) > amax, abs(a), amax)
        end
    end
    finite ||
        throw(NumericalError(@msg("the symmetric eigensolver needs a finite matrix; the lower triangle of A has a non-finite entry")))
    for j in axes(W, 2), i in (j + 1):lastindex(W, 1)
        W[j, i] = W[i, j]
    end
    iszero(_value(amax)) && return one(T)
    k = exponent(_value(amax))
    # 2^−k in two factors, each finite: 2^−k itself overflows when amax is subnormal. Each product
    # is exact except where an entry ends below floatmin(T).
    h = -k ÷ 2
    s1, s2 = _pow2(T, h), _pow2(T, -k - h)
    for i in eachindex(W)
        W[i] = W[i] * s1 * s2
    end
    return T(_pow2(T, k))
end

# The symmetric `ws.A`, held in both triangles, reduced to the tridiagonal `ws.d`, `ws.e` by the
# reflectors `I − τ v vᵀ`, one per column k ≤ n − 2: `v` (with `v[k+1] = 1`) is stored below the
# diagonal of column k of `ws.A` and `τ` in `ws.tau[k]`. `ws.λ` holds the vector `p = τ A v`, then
# `w`. The trailing block is updated in both triangles, so `A v` is a sum of its columns, with no dot
# products: the compiler does not reorder a floating-point sum, so a dot product does not use the
# full vector width that a sum of columns uses.
#
# Each reflector is built as LAPACK's `dlarfg` builds it: from the column scaled by the power of
# two that brings its largest magnitude into [1, 2), so no square that matters underflows (a
# column of entries far below the largest of the matrix otherwise gives a reflector that is not
# orthogonal), and with the sign of e[k] opposite to that of the first entry, so `v[k+1]` has no
# cancellation. A column whose entries are all below floatmin(T), beside a largest entry in
# [1, 2), is left as it is.
function _tridiagonalize!(ws::EigenWorkspace{T}) where {T}
    n, a, d, e, tau, p = ws.n, ws.A, ws.d, ws.e, ws.tau, ws.λ
    for k in 1:(n - 2)
        x1 = a[k + 1, k]
        # Every entry is finite (`_copy_lower_scaled!` checks the input, and the orthogonal updates
        # keep every entry below n times the largest), so the comparison maximum is the maximum.
        cmax = abs(x1)
        for i in (k + 2):n
            x = abs(a[i, k])
            cmax = ifelse(x > cmax, x, cmax)
        end
        s = cmax >= floatmin(_value_type(T)) ? _pow2(T, -exponent(_value(cmax))) : zero(_value_type(T))
        σ = zero(T)
        for i in (k + 2):n
            σ += (a[i, k] * s)^2
        end
        if iszero(σ)
            tau[k] = zero(T)
            e[k] = x1
            continue
        end
        α = x1 * s
        μ = -copysign(sqrt(α^2 + σ), α)
        v1 = α - μ
        β = (μ - α) / μ
        a[k + 1, k] = one(T)
        for i in (k + 2):n
            a[i, k] = a[i, k] * s / v1
        end
        tau[k] = β
        e[k] = μ / s
        _symv!(p, a, k)
        pv = zero(T)
        for i in (k + 1):n
            p[i] *= β
            pv += p[i] * a[i, k]
        end
        # w = p − (β pᵀv / 2) v, then A₂₂ ← A₂₂ − v wᵀ − w vᵀ.
        c = β * pv / 2
        for i in (k + 1):n
            p[i] -= c * a[i, k]
        end
        _rank2_update!(a, p, k)
    end
    for k in 1:n
        d[k] = a[k, k]
    end
    n >= 2 && (e[n - 1] = a[n, n - 1])
    e[n] = zero(T)
    return nothing
end

# `p[k+1:n] = A₂₂ v`, with A₂₂ = `a[k+1:n, k+1:n]` (both triangles) and `v = a[k+1:n, k]`: the
# columns of A₂₂ times the entries of `v`, added four columns per pass over the rows.
function _symv!(p::Vector{T}, a::Matrix{T}, k::Int) where {T}
    n = size(a, 1)
    pk = view(p, (k + 1):n)
    fill!(pk, zero(T))
    for j in (k + 1):4:(n - 3)
        v0, v1, v2, v3 = a[j, k], a[j + 1, k], a[j + 2, k], a[j + 3, k]
        c0, c1, c2, c3 = view(a, (k + 1):n, j), view(a, (k + 1):n, j + 1), view(a, (k + 1):n, j + 2), view(a, (k + 1):n, j + 3)
        for i in eachindex(pk)
            pk[i] = muladd(c3[i], v3, muladd(c2[i], v2, muladd(c1[i], v1, muladd(c0[i], v0, pk[i]))))
        end
    end
    for j in (n - (n - k) % 4 + 1):n
        vj, cj = a[j, k], view(a, (k + 1):n, j)
        for i in eachindex(pk)
            pk[i] = muladd(cj[i], vj, pk[i])
        end
    end
    return nothing
end

# `A₂₂ ← A₂₂ − v wᵀ − w vᵀ` on both triangles of `a[k+1:n, k+1:n]`, with `v = a[k+1:n, k]` and
# `w = p[k+1:n]`, four columns per pass over the rows.
function _rank2_update!(a::Matrix{T}, p::Vector{T}, k::Int) where {T}
    n = size(a, 1)
    vk, pk = view(a, (k + 1):n, k), view(p, (k + 1):n)
    for j in (k + 1):4:(n - 3)
        v0, v1, v2, v3 = a[j, k], a[j + 1, k], a[j + 2, k], a[j + 3, k]
        w0, w1, w2, w3 = p[j], p[j + 1], p[j + 2], p[j + 3]
        c0, c1, c2, c3 = view(a, (k + 1):n, j), view(a, (k + 1):n, j + 1), view(a, (k + 1):n, j + 2), view(a, (k + 1):n, j + 3)
        for i in eachindex(vk)
            x, y = vk[i], pk[i]
            c0[i] -= x * w0 + y * v0
            c1[i] -= x * w1 + y * v1
            c2[i] -= x * w2 + y * v2
            c3[i] -= x * w3 + y * v3
        end
    end
    for j in (n - (n - k) % 4 + 1):n
        vj, wj, cj = a[j, k], p[j], view(a, (k + 1):n, j)
        for i in eachindex(vk)
            cj[i] -= vk[i] * wj + pk[i] * vj
        end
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
# parity: the compiler does not reorder a floating-point sum, so the two-row step is what lets it
# use vector instructions for the dot products.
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
# `|e[m]| ≤ eps(T) (|d[m]| + |d[m+1]|) + √floatmin(T)`. The absolute floor is LAPACK `dsteqr`'s:
# it adds `safmin` = floatmin(T) to its test on e[m]². It deflates an `e[m]` beside diagonal entries
# so small that the relative bound underflows, which the rotations cannot reduce further; beside a
# largest entry in [1, 2) it is negligible.
function _ql!(ws::EigenWorkspace{T}) where {T}
    n, d, e, z, cs, sn = ws.n, ws.d, ws.e, ws.A, ws.tau, ws.λ
    maxsteps = 30 * n
    steps = 0
    plo, phi = 1, 0
    for l in 1:n
        while true
            m = l
            while m < n
                abs(e[m]) <= eps(_value_type(T)) * (abs(d[m]) + abs(d[m + 1])) + sqrt(floatmin(_value_type(T))) && break
                m += 1
            end
            m == l && break
            steps >= maxsteps &&
                throw(NumericalError(@msg("the symmetric eigensolver did not converge in $(maxsteps) sweeps")))
            steps += 1
            # The Wilkinson shift: the eigenvalue of the leading 2×2 block nearer to d[l].
            g = (d[l + 1] - d[l]) / (2 * e[l])
            r = _hypot1(g)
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
                # below the largest one, the rotation comes from f and g scaled by a power of two.
                h = muladd(g, g, f * f)
                if floatmin(_value_type(T)) <= h <= floatmax(_value_type(T))
                    r = sqrt(h)
                    s, c = f / r, g / r
                else
                    r, s, c = _scaled_rotation(f, g)
                end
                e[i + 1] = r
                if iszero(r)
                    # A zero rotation (f = g = 0) splits the matrix at i + 1.
                    d[i + 1] -= p
                    e[m] = zero(T)
                    last = i + 1
                    break
                end
                # The recurrence is one chain of dependent operations; each fused multiply-add
                # (here and in `h`) is one operation on it instead of two, and `2b`, which does not
                # depend on this rotation, keeps the doubling off it.
                g = d[i + 1] - p
                r = muladd(d[i] - g, s, c * (2 * b))
                p = s * r
                d[i + 1] = g + p
                g = muladd(c, r, -b)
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

# r = √(f² + g²), s = f / r and c = g / r from f and g scaled by the power of two that brings the
# larger magnitude into [1, 2), as LAPACK's `dlartg` scales them: the sum of squares is then a normal
# number, and s and c keep full precision when f and g are subnormal. `ldexp` keeps every scaling
# exact. r = 0 when f = g = 0; a non-finite f or g, from a non-finite tridiagonal matrix, gives a
# non-finite r, so the step limit reports it.
function _scaled_rotation(f::T, g::T) where {T}
    m = max(abs(f), abs(g))
    (iszero(_value(m)) || !isfinite(m)) && return m, zero(T), one(T)
    k = exponent(_value(m))
    fs, gs = f * _pow2(T, -k), g * _pow2(T, -k)
    rs = sqrt(fs * fs + gs * gs)
    return rs * _pow2(T, k), fs / rs, gs / rs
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
        # Adding +0.0 stores a zero eigenvalue as +0.0, so −0.0 and +0.0 do not break the ascending order.
        λ[l0 + rank + 1] = di * scale + zero(T)
        for k in 1:n
            V[r0 + k, c0 + rank + 1] = z[k, i]
        end
    end
    return nothing
end
