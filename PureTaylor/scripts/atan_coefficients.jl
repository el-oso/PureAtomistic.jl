# The polynomial of `fast_atan` (src/fast.jl): for Float64 and for Float32, the minimax polynomial
# of atan on the reduced interval |t| ≤ tan(π/8), its coefficients rounded to the type, and its
# maximum error. Uses Base and BigFloat only. Not run by the test suite.
#
#     julia PureTaylor/scripts/atan_coefficients.jl
#
# atan is odd, so the polynomial is t + t·z·P(z) with z = t² and P of degree n - 1 (n coefficients).
# P is the minimax fit, by the Remez exchange in 256-bit BigFloat, of g(z) = (atan(t)/t - 1)/z under
# the weight that makes the error relative to atan: (t + t·z·P(z) - atan(t))/atan(t) =
# w(z)·(P(z) - g(z)) with w(z) = z·t/atan(t). g is summed from its series, which converges on the
# interval (z ≤ tan²(π/8) ≈ 0.17).
#
# For each type and each n from 1 upward the script rounds the n coefficients to the type, prints
# the rounded polynomial's maximum relative error on the interval against MPFR's atan, and measures
# the whole kernel: `kernel` below repeats the reductions and the evaluation of `fast_atan` in the
# type, and its error is taken in ulps of the rounded atan(big(x)) over the points of `sample_points`.
# The degree of `fast_atan` is the smallest n whose kernel error is at most 2 ulps; the script
# prints its coefficients in the form src/fast.jl holds them, and the error of the kernel at that
# degree without the correction `dt` of the reductions' roundings.

setprecision(BigFloat, 256)

const B = tan(big(π) / 8)        # the reduced interval is |t| ≤ B
const ZMAX = B^2

# g(z) = Σ_{k≥0} (-1)^(k+1) z^k/(2k+3), summed until the terms drop below the precision.
function g(z::BigFloat)
    s, term, k = zero(BigFloat), one(BigFloat), 0
    while true
        t = (isodd(k + 1) ? -term : term) / (2k + 3)
        s += t
        abs(t) < eps(BigFloat) * abs(s) && return s
        term *= z
        k += 1
    end
    return
end
w(z::BigFloat) = z / (1 + z * g(z))
horner(z, c) = foldr((ci, acc) -> ci + z * acc, c; init = zero(z))
err(z::BigFloat, c) = w(z) * (horner(z, c) - g(z))

# Solves A·x = y by Gaussian elimination with partial pivoting.
function solve(A::Matrix{BigFloat}, y::Vector{BigFloat})
    A, y = copy(A), copy(y)
    m = size(A, 1)
    for k in 1:m
        p = k - 1 + argmax(abs.(A[k:m, k]))
        A[k, :], A[p, :] = A[p, :], A[k, :]
        y[k], y[p] = y[p], y[k]
        for i in (k + 1):m
            f = A[i, k] / A[k, k]
            A[i, :] .-= f .* A[k, :]
            y[i] -= f * y[k]
        end
    end
    x = similar(y)
    for k in m:-1:1
        x[k] = (y[k] - sum(A[k, j] * x[j] for j in (k + 1):m; init = zero(BigFloat))) / A[k, k]
    end
    return x
end

# The point of largest |err| in [lo, hi], by golden-section search.
function refine(lo::BigFloat, hi::BigFloat, c)
    φ = (sqrt(big(5)) - 1) / 2
    for _ in 1:60
        a, b = hi - φ * (hi - lo), lo + φ * (hi - lo)
        abs(err(a, c)) > abs(err(b, c)) ? (hi = b) : (lo = a)
    end
    return (lo + hi) / 2
end

# The n coefficients of the minimax P and the levelled error E.
function remez(n::Int)
    zs = [ZMAX * (1 - cospi(big(i + 1) / (n + 1))) / 2 for i in 0:n]
    M = 400 * (n + 1)
    grid = [ZMAX * (1 - cospi(big(k) / M)) / 2 for k in 1:M]
    c = zeros(BigFloat, n)
    for _ in 1:100
        A = [j <= n ? w(zs[i]) * zs[i]^(j - 1) : -(-1)^(i - 1) * one(BigFloat) for i in 1:(n + 1), j in 1:(n + 1)]
        x = solve(A, [w(z) * g(z) for z in zs])
        c = x[1:n]
        # One extremum per run of constant sign on the grid, refined between its grid neighbors.
        es = [err(z, c) for z in grid]
        runs = Vector{Int}[]
        for k in eachindex(es)
            if isempty(runs) || sign(es[k]) != sign(es[last(runs)[1]])
                push!(runs, [k])
            else
                push!(last(runs), k)
            end
        end
        ext = [r[argmax(abs.(es[r]))] for r in runs]
        while length(ext) > n + 1
            abs(es[first(ext)]) < abs(es[last(ext)]) ? popfirst!(ext) : pop!(ext)
        end
        length(ext) == n + 1 || error("remez: $(length(ext)) extrema for n = $n")
        new = [refine(grid[max(k - 1, 1)], grid[min(k + 1, M)], c) for k in ext]
        mags = [abs(err(z, c)) for z in new]
        zs = new
        (maximum(mags) - minimum(mags)) <= big(1.0e-12) * maximum(mags) && break
    end
    return c
end

# The rounded polynomial's largest relative error against MPFR's atan, on a grid of t ∈ (0, B].
function max_poly_error(c::NTuple{N, T}) where {N, T}
    cb = big.(c)
    return maximum(1:20000) do k
        t = B * big(k) / 20000
        z = t * t
        p = t + t * z * horner(z, cb)
        abs(p - atan(t)) / atan(t)
    end
end

# The reductions and the evaluation of `fast_atan` (src/fast.jl), in T.
pi_parts(::Type{T}, k) where {T} = (hi = T(big(π) / k); (hi, T(big(π) / k - big(hi))))

function kernel(x::T, c::NTuple{N, T}; corrected = true) where {N, T}
    pi2_hi, pi2_lo = pi_parts(T, 2)
    pi4_hi, pi4_lo = pi_parts(T, 4)
    ax = abs(x)
    inverted = ax > one(T)
    v = inv(ax)
    u = ifelse(inverted, v, ax)
    du = ifelse(inverted, fma(-v, ax, one(T)) * v, zero(T))
    shifted = u > T(B)
    n = u - one(T)
    en = u - (n + one(T))
    d = u + one(T)
    ed = u - (d - one(T))
    id = inv(d)
    q = n * id
    dq = (fma(-q, d, n) + (en + du) - q * (ed + du)) * id
    t = ifelse(shifted, q, u)
    dt = corrected ? ifelse(shifted, dq, du) : zero(T)
    z = t * t
    p = fma(t * z, foldr((ci, acc) -> fma(z, acc, ci), c[1:(end - 1)]; init = c[end]), t)
    hi = ifelse(shifted, pi4_hi, ifelse(inverted, pi2_hi, zero(T)))
    lo = ifelse(shifted, pi4_lo, ifelse(inverted, pi2_lo, zero(T)))
    s = ifelse(inverted, -one(T), one(T))
    return copysign(hi + (fma(s, fma(-dt, z, dt), lo) + s * p), x)
end

ulps(y::T, r::BigFloat) where {T} = y == r ? 0.0 : Float64(abs(big(y) - r) / eps(T(r)))

# Positive points: log-uniform in [2^-30, 2^60] from a Weyl sequence, and around each reduction
# boundary (tan(π/8), 1 and 1/tan(π/8)) the 2000 floats on each side and a log-uniform spread of
# relative offsets in [2^-40, 2^-2] on both sides.
function sample_points(::Type{T}, n::Int) where {T}
    xs = T[]
    α = (sqrt(5.0) - 1) / 2
    for k in 1:n
        push!(xs, T(exp2(-30 + 90 * mod(k * α, 1.0))))
    end
    for b in (T(B), one(T), T(inv(B)))
        y = b
        for _ in 1:2000
            push!(xs, y)
            y = nextfloat(y)
        end
        y = prevfloat(b)
        for _ in 1:2000
            push!(xs, y)
            y = prevfloat(y)
        end
        for k in 1:(n ÷ 10)
            d = T(exp2(-40 + 38 * mod(k * α, 1.0)))
            push!(xs, b * (1 + d), b * (1 - d))
        end
    end
    return xs
end

function kernel_error(c::NTuple{N, T}, xs; corrected = true) where {N, T}
    worst, xw = 0.0, zero(T)
    setprecision(BigFloat, 128) do
        for x in xs
            e = ulps(kernel(x, c; corrected), atan(big(x)))
            e > worst && ((worst, xw) = (e, x))
        end
    end
    return worst, xw
end

literal(x::Float64) = repr(x)
literal(x::Float32) = repr(x)

for (T, nmax) in ((Float32, 8), (Float64, 14))
    println("$T:")
    xs = sample_points(T, 10^6)
    for n in 1:nmax
        c = T.(remez(n))
        ct = Tuple(c)
        pe = max_poly_error(ct)
        ke, xw = kernel_error(ct, xs)
        println("  n = $n: polynomial max relative error ", Float64(pe), " (", Float64(pe / eps(T)), " eps); kernel ", ke, " ulps at x = ", xw)
        if ke <= 2.0
            ku, xu = kernel_error(ct, xs; corrected = false)
            println("  without the correction dt: kernel ", ku, " ulps at x = ", xu)
            println("  coefficients of P, z⁰ first: (", join(literal.(c), ", "), ")")
            break
        end
    end
end
