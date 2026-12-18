# Computes the octahedrally symmetric spherical quadrature rules of src/dft/data/lebedev_orbits.jl.
#
# A rule is a list of orbits of the octahedral group with inversion. Orbit kinds and their sizes:
#   1 (1,0,0) 6   2 (1,1,0)/√2 12   3 (1,1,1)/√3 8   4 (a,a,b) 24   5 (a,b,0) 24   6 (a,b,c) 48.
# Every orbit carries one weight v per point. The rule integrates every octahedrally invariant
# polynomial of degree ≤ L exactly. On the unit sphere such a polynomial is a polynomial in
# e2 = XY+YZ+ZX and e3 = XYZ, X = x², Y = y², Z = z², so the conditions are
#     Σ_orbits v N e2^i e3^j = mean of e2^i e3^j over the sphere,   4i + 6j ≤ L,
# one equation per pair (i, j). The unknowns are the weights and the squared coordinates:
# p for kinds 4 (X = Y = p, Z = 1 - 2p) and 5 (X = p, Y = 1 - p, Z = 0); p, q for kind 6
# (X = p, Y = q, Z = 1 - p - q). The mean of X^a Y^b Z^c is exact rational arithmetic.
#
# The equations are multiplied by the orthonormalizing matrix of the invariants (orthobasis), which
# conditions the Jacobian.
#
# Usage: julia -t N lebedev_solve.jl [out.jl] [order ...]   (all orders by default)
# Solutions are found by Levenberg–Marquardt in Float64 from seeded random starts (one generator per
# start, seeded from SEED, the order and the start index), accepted when every weight is positive and the points are distinct and real, and polished
# by Newton's method in BigFloat to a residual below 1e-60. The data file stores a, b, v to 30
# significant digits.

using LinearAlgebra, Random, Printf

const SEED = 20261213
const PRECISION = 256
const MAXSTARTS = 400_000
# The search ends this many starts after the last new solution.
const PATIENCE = 20_000

# order => (degree, (n1, n2, n3, n4, n5, n6))
const ROWS = Dict(
    26 => (7, (1, 1, 1, 0, 0, 0)),
    50 => (11, (1, 1, 1, 1, 0, 0)),
    110 => (17, (1, 0, 1, 3, 1, 0)),
    194 => (23, (1, 1, 1, 4, 1, 1)),
    302 => (29, (1, 0, 1, 6, 2, 2)),
    434 => (35, (1, 1, 1, 7, 2, 4)),
    590 => (41, (1, 0, 1, 9, 3, 6)),
)
# Source of each rule's orbit structure and degree.
const CITE = Dict(
    26 => "Lebedev & Laikov, Dokl. Math. 59(3) 477-481 (1999): degree 7",
    50 => "Lebedev, USSR Comput. Math. Math. Phys. 15(1) 44-51 (1975): degree 11",
    110 => "Lebedev, USSR Comput. Math. Math. Phys. 15(1) 44-51 (1975): degree 17",
    194 => "Lebedev, USSR Comput. Math. Math. Phys. 16(2) 10-24 (1976): degree 23",
    302 => "Lebedev, Sib. Math. J. 18(1) 99-107 (1977): degree 29",
    434 => "Lebedev & Laikov, Dokl. Math. 59(3) 477-481 (1999): degree 35",
    590 => "Lebedev & Skorokhodov, Russ. Acad. Sci. Dokl. Math. 45(3) 587-592 (1992): degree 41",
)
const SIZES = (6, 12, 8, 24, 24, 48)
const NPARAM = (0, 0, 0, 1, 1, 2)

kinds(counts) = reduce(vcat, [fill(k, counts[k]) for k in 1:6])
pairs_ij(L) = [(i, j) for j in 0:(L ÷ 6) for i in 0:((L - 6j) ÷ 4)]

# Mean over the sphere of e2^i e3^j, exact.
function exact_mean(i, j)
    df(n) = n <= 0 ? big(1) : prod(big(1):2:big(2n - 1))   # (2n-1)!!
    num = Dict{NTuple{3,Int},BigInt}()
    for u in 0:i, v in 0:(i - u)
        w = i - u - v
        c = factorial(big(i)) ÷ (factorial(big(u)) * factorial(big(v)) * factorial(big(w)))
        key = (u + w + j, u + v + j, v + w + j)
        num[key] = get(num, key, big(0)) + c
    end
    s = 0 // 1
    for ((a, b, c), m) in num
        n = a + b + c
        s += m * (df(a) * df(b) * df(c)) // prod(big(1):2:big(2n + 1))
    end
    s
end

nunknowns(counts) = sum(counts[k] * (1 + NPARAM[k]) for k in 1:6)

# e2, e3 and their derivatives with respect to the orbit's parameters.
function invariants(kind, x::AbstractVector)
    T = eltype(x)
    if kind == 1
        (zero(T), zero(T), T[], T[])
    elseif kind == 2
        (T(1) / 4, zero(T), T[], T[])
    elseif kind == 3
        (T(1) / 3, T(1) / 27, T[], T[])
    elseif kind == 4
        p = x[1]
        (2p - 3p^2, p^2 - 2p^3, [2 - 6p], [2p - 6p^2])
    elseif kind == 5
        p = x[1]
        (p * (1 - p), zero(T), [1 - 2p], [zero(T)])
    else
        p, q = x
        r = 1 - p - q
        (p * q + (p + q) * r, p * q * r, [1 - 2p - q, 1 - p - 2q], [q * (r - p), p * (r - q)])
    end
end

# Scaled residual F_ij = Σ v N e2^i e3^j / I_ij - 1 and its Jacobian in the unknowns.
function residual_jacobian(ks, prs, means, u::AbstractVector{T}) where {T}
    m = length(prs)
    n = length(u)
    F = zeros(T, m)
    J = zeros(T, m, n)
    pos = 1
    for kd in ks
        v = u[pos]
        np = NPARAM[kd]
        x = u[pos + 1:pos + np]
        e2, e3, d2, d3 = invariants(kd, x)
        N = SIZES[kd]
        for (r, (i, j)) in enumerate(prs)
            t = e2^i * e3^j
            F[r] += v * N * t / means[r]
            J[r, pos] = N * t / means[r]
            for a in 1:np
                dt = (i > 0 ? i * e2^(i - 1) * e3^j * d2[a] : zero(T)) + (j > 0 ? j * e2^i * e3^(j - 1) * d3[a] : zero(T))
                J[r, pos + a] = v * N * dt / means[r]
            end
        end
        pos += 1 + np
    end
    F .-= 1
    F, J
end

function randomstart(rng, ks)
    u = Float64[]
    ws = rand(rng, length(ks)) .+ 0.05
    ws ./= sum(ws[k] * SIZES[ks[k]] for k in eachindex(ks))
    for (k, kd) in enumerate(ks)
        push!(u, ws[k])
        kd == 4 && push!(u, 0.5 * rand(rng))
        kd == 5 && push!(u, 0.5 * rand(rng))
        if kd == 6
            p = rand(rng) / 3
            q = p + (1 - 3p) / 2 * rand(rng)
            push!(u, p, q)
        end
    end
    u
end

# Orthonormal basis of the octahedral invariants under the sphere's mean: φ = C t for the monomials
# t = e2^i e3^j. The moment equations Σ v N t - mean = 0 are multiplied by C, which makes the Jacobian
# well conditioned; the roots are unchanged.
function orthobasis(prs)
    setprecision(BigFloat, 512) do
        n = length(prs)
        G = [BigFloat(exact_mean(prs[a][1] + prs[b][1], prs[a][2] + prs[b][2])) for a in 1:n, b in 1:n]
        Float64.(inv(cholesky(Symmetric(G)).L))
    end
end

function orthogonal_residual(ks, prs, means, C, u)
    F, J = residual_jacobian(ks, prs, means, u)
    C * (F .* means), C * (J .* means)
end

function lm(ks, prs, means, C, u; maxit = 1500)
    λ = 1e-3
    F, J = orthogonal_residual(ks, prs, means, C, u)
    c = dot(F, F)
    for _ in 1:maxit
        c < 1e-26 && return u, c
        A = J' * J
        g = J' * F
        while true
            δ = try
                -((A + λ * Diagonal(diag(A) .+ 1e-12)) \ g)
            catch
                return u, Inf
            end
            un = u + δ
            Fn, Jn = orthogonal_residual(ks, prs, means, C, un)
            cn = dot(Fn, Fn)
            if cn < c
                u, F, J, c = un, Fn, Jn, cn
                λ = max(λ / 5, 1e-15)
                break
            end
            λ *= 4
            λ > 1e12 && return u, c
        end
    end
    u, c
end

# Canonical, validated form of a Float64 candidate; nothing when it is not an admissible rule.
function admissible(ks, u)
    out = copy(u)
    pos = 1
    for kd in ks
        out[pos] > 0 || return nothing
        np = NPARAM[kd]
        if kd == 4
            0 < out[pos + 1] < 0.5 || return nothing
            abs(out[pos + 1] - 1 / 3) > 1e-6 || return nothing
        elseif kd == 5
            p = out[pos + 1]
            0 < p < 1 || return nothing
            p = min(p, 1 - p)
            p > 1e-6 || return nothing
            out[pos + 1] = p
        elseif kd == 6
            p, q = out[pos + 1], out[pos + 2]
            r = 1 - p - q
            s = sort([p, q, r])
            s[1] > 1e-6 || return nothing
            (s[2] - s[1] > 1e-6 && s[3] - s[2] > 1e-6) || return nothing
            out[pos + 1], out[pos + 2] = s[1], s[2]
        end
        pos += 1 + np
    end
    out
end

function newton!(ks, prs, means, u::Vector{T}; maxit = 60) where {T}
    for _ in 1:maxit
        F, J = residual_jacobian(ks, prs, means, u)
        maximum(abs, F) < (T === BigFloat ? T(10)^-70 : 1e-15) && break
        u = u - J \ F
    end
    u
end

# Point coordinates (a, b) of an orbit for orbit_points!: kind 4 (a,a,b), 5 (a,b,0), 6 (a,b,c).
function orbit_ab(kd, x)
    T = eltype(x)
    kd == 4 ? (sqrt(x[1]), sqrt(1 - 2x[1])) :
    kd == 5 ? (sqrt(x[1]), sqrt(1 - x[1])) :
    kd == 6 ? (sqrt(x[1]), sqrt(x[2])) : (zero(T), zero(T))
end

# Every point and weight of a rule, sorted: the rule as a set, independent of how its orbits are
# labeled, ordered or parametrized.
function expand(ks, u::AbstractVector{T}) where {T}
    perms = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
    pts = Vector{NTuple{4,T}}()
    pos = 1
    for kd in ks
        v = u[pos]
        x = u[pos + 1:pos + NPARAM[kd]]
        sq = if kd == 1
            (T(1), T(0), T(0))
        elseif kd == 2
            (sqrt(T(1) / 2), sqrt(T(1) / 2), T(0))
        elseif kd == 3
            (sqrt(T(1) / 3), sqrt(T(1) / 3), sqrt(T(1) / 3))
        elseif kd == 4
            (sqrt(x[1]), sqrt(x[1]), sqrt(1 - 2x[1]))
        elseif kd == 5
            (sqrt(x[1]), sqrt(1 - x[1]), T(0))
        else
            (sqrt(x[1]), sqrt(x[2]), sqrt(1 - x[1] - x[2]))
        end
        seen = Set{NTuple{3,T}}()
        for p in perms, s in 0:7
            t = ntuple(d -> (isodd(s >> (d - 1)) ? -1 : 1) * sq[p[d]], 3)
            t in seen && continue
            push!(seen, t)
            push!(pts, (t[1], t[2], t[3], v))
        end
        pos += 1 + NPARAM[kd]
    end
    sort!(pts; by = q -> map(c -> round(Float64(c), digits = 8), q))
    pts
end

function sameset(ks, a, b, tol)
    pa, pb = expand(ks, a), expand(ks, b)
    length(pa) == length(pb) && all(maximum(abs, collect(x) .- collect(y)) < tol for (x, y) in zip(pa, pb))
end

function solve_order(order)
    L, counts = ROWS[order]
    ks = kinds(counts)
    prs = pairs_ij(L)
    @assert sum(counts[k] * SIZES[k] for k in 1:6) == order "orbit counts do not give $order points"
    nu, ne = nunknowns(counts), length(prs)
    println("order $order: degree $L, unknowns $nu, equations $ne")
    nu == ne || error("order $order: system is not square ($nu unknowns, $ne equations)")
    means = [Float64(exact_mean(i, j)) for (i, j) in prs]
    C = orthobasis(prs)
    found = Vector{Vector{Float64}}()
    starts = 0
    last_new = 0
    # Each start has its own generator, so the result does not depend on the thread count. Starts run
    # in rounds; the rounds' candidates are merged in start order.
    round = 8 * Threads.nthreads()
    while starts < MAXSTARTS && (isempty(found) || starts - last_new < PATIENCE)
        cand = Vector{Union{Nothing,Vector{Float64}}}(nothing, round)
        Threads.@threads for k in 1:round
            u0 = randomstart(Xoshiro(SEED + 100_000 * order + starts + k), ks)
            u, c = lm(ks, prs, means, C, u0)
            c < 1e-16 || continue
            u = newton!(ks, prs, means, u)
            a = admissible(ks, u)
            a === nothing && continue
            F, _ = residual_jacobian(ks, prs, means, a)
            maximum(abs, F) < 1e-12 || continue
            cand[k] = a
        end
        for k in 1:round
            a = cand[k]
            a === nothing && continue
            any(f -> sameset(ks, f, a, 1e-7), found) && continue
            push!(found, a)
            last_new = starts + k
            println("  start $(starts + k): solution $(length(found))")
        end
        starts += round
    end
    isempty(found) && error("order $order: no admissible solution in $starts starts (seed $SEED)")
    println("  $(length(found)) distinct admissible solution(s) in $starts starts")
    ks, prs, found, starts
end

function polish(ks, prs, u)
    setprecision(BigFloat, PRECISION) do
        means = [BigFloat(exact_mean(i, j)) for (i, j) in prs]
        ub = newton!(ks, prs, means, BigFloat.(u))
        F, _ = residual_jacobian(ks, prs, means, ub)
        res = maximum(abs, F)
        res < big"1e-60" || error("polished residual $res not below 1e-60")
        ub, res
    end
end

function fmt(x)
    s = setprecision(BigFloat, PRECISION) do
        @sprintf("%.29e", x)   # 30 significant digits
    end
    s
end

function main(args)
    out = isempty(args) ? "lebedev_orbits.jl" : args[1]
    orders = length(args) > 1 ? parse.(Int, args[2:end]) : sort(collect(keys(ROWS)))
    io = IOBuffer()
    println(io, "# Octahedral orbit tables of the Lebedev-type quadrature rules, order = number of points.")
    println(io, "# Computed by QuantumEngine/test/scans/lebedev_solve.jl: Levenberg–Marquardt from seeded random")
    println(io, "# starts (seed $SEED + 100000 order + start index, Xoshiro) on the octahedral moment equations, polished by Newton's")
    println(io, "# method in $PRECISION-bit BigFloat to a residual below 1e-60. Each orbit is (kind, a, b, v):")
    println(io, "# kind 1 (1,0,0), 2 (1,1,0)/√2, 3 (1,1,1)/√3, 4 (a,a,b), 5 (a,b,0), 6 (a,b,c), c = √(1-a²-b²);")
    println(io, "# v is the weight of each point of the orbit, the weights of a rule sum to 1.")
    println(io, "# Values: 30 significant digits. License: MIT, with the package.")
    println(io, "const LEBEDEV_DEGREE = Dict{Int,Int}(")
    for o in orders
        println(io, "    $o => $(ROWS[o][1]),")
    end
    println(io, ")")
    println(io)
    println(io, "const LEBEDEV_ORBITS = Dict{Int,Vector{Tuple{Int,String,String,String}}}(")
    bad = false
    for o in orders
        ks, prs, found, starts = solve_order(o)
        polished = [polish(ks, prs, u)[1] for u in found]
        println("  $(length(polished)) truly distinct rule(s) as point sets")
        for ub in polished
            ws = BigFloat[]
            pos = 1
            for kd in ks
                push!(ws, ub[pos])
                pos += 1 + NPARAM[kd]
            end
            println("    min weight $(Float64(minimum(ws))), max/min $(Float64(maximum(ws) / minimum(ws)))")
        end
        if length(polished) > 1
            println("  STOP: order $o has more than one distinct rule; none stored")
            bad = true
            continue
        end
        ub = only(polished)
        println(io, "    # $(CITE[o])")
        println(io, "    $o => [")
        pos = 1
        for kd in ks
            v = ub[pos]
            x = ub[pos + 1:pos + NPARAM[kd]]
            a, b = setprecision(() -> orbit_ab(kd, x), BigFloat, PRECISION)
            println(io, "        ($kd, \"$(fmt(a))\", \"$(fmt(b))\", \"$(fmt(v))\"),")
            pos += 1 + NPARAM[kd]
        end
        println(io, "    ],")
    end
    println(io, ")")
    write(out, take!(io))
    println("wrote $out")
    bad && exit(1)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main(ARGS)
end
