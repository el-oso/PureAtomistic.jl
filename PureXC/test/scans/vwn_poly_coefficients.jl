# The polynomials of `_vwn_h_poly` and `_vwn_g_poly` (src/lda/vwn.jl), for Float64 and Float32: the
# minimax polynomial P of S(w) = Σₖ sᵏ w^k/(2k + 3) relative to S, with s = 1 for h(t) = atanh(t) − t
# = t³·S(t²) on w ∈ [0, 1/4] and s = −1 for g(t) = t − atan(t) = t³·S(t²) on w ∈ [0, tan²(0.405)].
# Uses Base and BigFloat only. Not run by the test suite.
#
#     julia PureXC/test/scans/vwn_poly_coefficients.jl
#
# P is the Remez exchange fit in 256-bit BigFloat, as in PureTaylor/scripts/atan_coefficients.jl.
# For each type the script takes the smallest number of coefficients whose rounded polynomial has a
# relative error of at most 0.3 eps of the type, prints it, the largest error of t³·P(t²)
# evaluated in the type by Horner's rule with fused multiply-adds (against the 256-bit function, at
# 20000 points of t), and the coefficients, w⁰ first.

setprecision(BigFloat, 256)

const SIGN = Ref(1)
const ZMAX = Ref(big(0.25))

function g(z::BigFloat)
    s, term, k = zero(BigFloat), one(BigFloat), 0
    while true
        t = (SIGN[]^k) * term / (2k + 3)
        s += t
        abs(t) < eps(BigFloat) * abs(s) && return s
        term *= z
        k += 1
    end
    return
end
w(z::BigFloat) = 1 / g(z)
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
    zs = [ZMAX[] * (1 - cospi(big(i + 1) / (n + 1))) / 2 for i in 0:n]
    M = 400 * (n + 1)
    grid = [ZMAX[] * (1 - cospi(big(k) / M)) / 2 for k in 1:M]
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

exact(t::BigFloat) = SIGN[] == 1 ? atanh(t) - t : t - atan(t)

function evaluated_error(c::NTuple{N, T}) where {N, T}
    tmax = sqrt(ZMAX[])
    return maximum(1:20000) do k
        t = T(tmax * big(k) / 20000)
        v = t * (t * t) * foldr((ci, acc) -> fma(t * t, acc, ci), c[1:(end - 1)]; init = c[end])
        r = exact(big(t))
        Float64(abs(big(v) - r) / r / eps(T))
    end
end

for (name, s, zmax) in (("h, _VWN_H_COEFFS", 1, big(1) / 4), ("g, _VWN_G_COEFFS", -1, tan(big(0.405))^2))
    SIGN[], ZMAX[] = s, zmax
    for T in (Float64, Float32)
        for n in 3:20
            c = T.(remez(n))
            pe = maximum(z -> abs(err(z, big.(c))), range(big(0), ZMAX[]; length = 4001)) / eps(T)
            pe <= 0.3 || continue
            println(
                name, " ", T, ": n = ", n, ", polynomial ", round(Float64(pe); digits = 2), " eps, evaluated ",
                round(evaluated_error(Tuple(c)); digits = 2), " eps"
            )
            println("  ", Tuple(c))
            break
        end
    end
end
