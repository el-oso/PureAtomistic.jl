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
# conditions the Jacobian. Solutions are found by Levenberg–Marquardt in Float64 from seeded random
# starts (one generator per start, seeded from SEED, the order and the start index), accepted when
# every weight is positive and the points are distinct and real, and polished by Newton's method in
# BigFloat to a residual below 1e-60. The orbits of each kind are sorted by their parameters, so
# the table does not depend on the order in which a search found them. The data file stores
# a, b, v to 30 significant digits.
#
# The numerical kernels are in the module LebedevKernels, which carries the package's StrictMode
# policy; the driver around it (exact arithmetic, the search loop, text output) does not.
#
# Usage:
#   julia -t N lebedev_solve.jl solve FRAGMENT ORDER[:n1,n2,n3,n4,n5,n6]
#   julia -t N lebedev_solve.jl merge OUT FRAGMENT...
# `solve` searches one rule for at most LEBEDEV_BUDGET seconds (default 3600) and writes its table
# fragment, or exits with status 3 when no admissible solution was found in the budget. `merge` joins
# fragments into the data file.

module LebedevKernels

    using LinearAlgebra, Random
    using StrictMode: @strict_policy

    export SIZES, NPARAM, orbit_invariants, residual_jacobian, orthogonal_residual, lm, newton,
        admissible, randomstart, worst_orbit, orbit_positions

    const SIZES = (6, 12, 8, 24, 24, 48)
    const NPARAM = (0, 0, 0, 1, 1, 2)

    # (e2, e3, ∂e2/∂p, ∂e2/∂q, ∂e3/∂p, ∂e3/∂q) of an orbit with parameters p, q.
    function orbit_invariants(kd::Int, p::T, q::T) where {T}
        z = zero(T)
        return if kd == 1
            (z, z, z, z, z, z)
        elseif kd == 2
            (T(1) / 4, z, z, z, z, z)
        elseif kd == 3
            (T(1) / 3, T(1) / 27, z, z, z, z)
        elseif kd == 4
            (2p - 3p^2, p^2 - 2p^3, 2 - 6p, z, 2p - 6p^2, z)
        elseif kd == 5
            (p * (1 - p), z, 1 - 2p, z, z, z)
        else
            r = 1 - p - q
            (p * q + (p + q) * r, p * q * r, 1 - 2p - q, 1 - p - 2q, q * (r - p), p * (r - q))
        end
    end

    # Scaled residual F_ij = Σ v N e2^i e3^j / I_ij - 1 and its Jacobian in the unknowns.
    function residual_jacobian(ks::Vector{Int}, prs::Vector{Tuple{Int, Int}}, means::Vector{T}, u::Vector{T}) where {T}
        m = length(prs)
        F = zeros(T, m)
        J = zeros(T, m, length(u))
        pos = 1
        for kd in ks
            v = u[pos]
            np = NPARAM[kd]
            p = np >= 1 ? u[pos + 1] : zero(T)
            q = np >= 2 ? u[pos + 2] : zero(T)
            e2, e3, d2p, d2q, d3p, d3q = orbit_invariants(kd, p, q)
            N = SIZES[kd]
            for r in 1:m
                i, j = prs[r]
                t = e2^i * e3^j
                F[r] += v * N * t / means[r]
                J[r, pos] = N * t / means[r]
                for a in 1:np
                    d2 = a == 1 ? d2p : d2q
                    d3 = a == 1 ? d3p : d3q
                    dt = (i > 0 ? i * e2^(i - 1) * e3^j * d2 : zero(T)) + (j > 0 ? j * e2^i * e3^(j - 1) * d3 : zero(T))
                    J[r, pos + a] = v * N * dt / means[r]
                end
            end
            pos += 1 + np
        end
        F .-= 1
        return F, J
    end

    # The residual and Jacobian multiplied by C: the equations in an orthonormal basis of the invariants.
    function orthogonal_residual(ks::Vector{Int}, prs::Vector{Tuple{Int, Int}}, means::Vector{Float64}, C::Matrix{Float64}, u::Vector{Float64})
        F, J = residual_jacobian(ks, prs, means, u)
        return C * (F .* means), C * (J .* means)
    end

    # Levenberg–Marquardt on the orthonormalized residual; returns the last iterate and its squared residual.
    function lm(ks::Vector{Int}, prs::Vector{Tuple{Int, Int}}, means::Vector{Float64}, C::Matrix{Float64}, u::Vector{Float64}, maxit::Int)
        λ = 1.0e-3
        F, J = orthogonal_residual(ks, prs, means, C, u)
        c = dot(F, F)
        for _ in 1:maxit
            c < 1.0e-26 && return u, c
            A = J' * J
            g = J' * F
            while true
                fac = lu(A + λ * Diagonal(diag(A) .+ 1.0e-12); check = false)
                issuccess(fac) || return u, Inf
                δ = -(fac \ g)
                un = u + δ
                Fn, Jn = orthogonal_residual(ks, prs, means, C, un)
                cn = dot(Fn, Fn)
                if cn < c
                    u, F, J, c = un, Fn, Jn, cn
                    λ = max(λ / 5, 1.0e-15)
                    break
                end
                λ *= 4
                λ > 1.0e12 && return u, c
            end
        end
        return u, c
    end

    # Newton's method on the scaled residual until its largest entry is below tol.
    function newton(ks::Vector{Int}, prs::Vector{Tuple{Int, Int}}, means::Vector{T}, u::Vector{T}, tol::T, maxit::Int) where {T}
        for _ in 1:maxit
            F, J = residual_jacobian(ks, prs, means, u)
            maximum(abs, F) < tol && break
            u = u - J \ F
        end
        return u
    end

    # The index of the first unknown of each orbit.
    function orbit_positions(ks::Vector{Int})
        pos = Vector{Int}(undef, length(ks))
        c = 1
        for (k, kd) in enumerate(ks)
            pos[k] = c
            c += 1 + NPARAM[kd]
        end
        return pos
    end

    # The canonical form of a candidate solution, or an empty vector when it is not an admissible rule:
    # positive weights, real distinct points, each orbit's parameters in canonical order (kind 5: p ≤ 1/2;
    # kind 6: p < q < 1 - p - q), and the orbits of each kind sorted by their parameters.
    function admissible(ks::Vector{Int}, u::Vector{Float64})
        blocks = Vector{NTuple{4, Float64}}()
        for (kd, pos) in zip(ks, orbit_positions(ks))
            v = u[pos]
            v > 0 || return Float64[]
            p = NPARAM[kd] >= 1 ? u[pos + 1] : 0.0
            q = NPARAM[kd] >= 2 ? u[pos + 2] : 0.0
            if kd == 4
                (0 < p < 0.5 && abs(p - 1 / 3) > 1.0e-6) || return Float64[]
            elseif kd == 5
                0 < p < 1 || return Float64[]
                p = min(p, 1 - p)
                p > 1.0e-6 || return Float64[]
            elseif kd == 6
                r = 1 - p - q
                lo = min(p, q, r)
                hi = max(p, q, r)
                mid = p + q + r - lo - hi
                (lo > 1.0e-6 && mid - lo > 1.0e-6 && hi - mid > 1.0e-6) || return Float64[]
                p, q = lo, mid
            end
            push!(blocks, (v, p, q, Float64(kd)))
        end
        sort!(blocks; by = b -> (b[4], b[2], b[3]))
        out = Float64[]
        for b in blocks
            push!(out, b[1])
            NPARAM[Int(b[4])] >= 1 && push!(out, b[2])
            NPARAM[Int(b[4])] >= 2 && push!(out, b[3])
        end
        return out
    end

    # A random start: positive weights summing to 1 and points spread over the sphere: the angle of an
    # (a,a,b) or (a,b,0) orbit uniform along its great-circle arc and an (a,b,c) point uniform on the
    # sphere, folded into the fundamental domain.
    function randomstart(rng::Xoshiro, ks::Vector{Int})
        u = Float64[]
        ws = rand(rng, length(ks)) .+ 0.05
        total = 0.0
        for k in eachindex(ks)
            total += ws[k] * SIZES[ks[k]]
        end
        ws ./= total
        for (k, kd) in enumerate(ks)
            push!(u, ws[k])
            kd == 4 && push!(u, sin(rand(rng) * π / 2)^2 / 2)
            if kd == 5
                p = sin(rand(rng) * π / 2)^2
                push!(u, min(p, 1 - p))
            end
            if kd == 6
                g = randn(rng, 3)
                s = sort!(g .^ 2 ./ sum(abs2, g))
                push!(u, s[1], s[2])
            end
        end
        return u
    end

    # The orbit with the largest residual: the one whose unknowns (weight and parameters) explain the
    # most of the orthonormalized residual of the rule `u`, by a least-squares fit of the residual to the
    # columns of that orbit's Jacobian. For a rule whose only error is in one orbit, that is the orbit.
    function worst_orbit(ks::Vector{Int}, prs::Vector{Tuple{Int, Int}}, means::Vector{Float64}, C::Matrix{Float64}, u::Vector{Float64})
        F, J = orthogonal_residual(ks, prs, means, C, u)
        best = 0
        bestgain = -1.0
        for (k, pos) in enumerate(orbit_positions(ks))
            A = J[:, pos:(pos + NPARAM[ks[k]])]
            gain = norm(A * (A \ F))
            if gain > bestgain
                best, bestgain = k, gain
            end
        end
        return best
    end

    # Last statements: the policy checks the functions defined above it, and :noalloc only on names ending in !.
    @strict_policy (:typestable, :noboxing)
    @strict_policy :noalloc only = r"!$"

end # module LebedevKernels

using .LebedevKernels
using LinearAlgebra, Random, Printf

const SEED = 20261213
const PRECISION = 256
const MAXSTARTS = 4_000_000
# The search ends this many starts after the last new solution, or at the second distinct solution.
const PATIENCE = 20_000
const LMITERATIONS = 1500

# order => (degree, (n1, n2, n3, n4, n5, n6)): the numbers of orbits of each kind.
const ROWS = Dict(
    6 => (3, (1, 0, 0, 0, 0, 0)),
    14 => (5, (1, 0, 1, 0, 0, 0)),
    26 => (7, (1, 1, 1, 0, 0, 0)),
    38 => (9, (1, 0, 1, 0, 1, 0)),
    50 => (11, (1, 1, 1, 1, 0, 0)),
    86 => (15, (1, 0, 1, 2, 1, 0)),
    110 => (17, (1, 0, 1, 3, 1, 0)),
    146 => (19, (1, 1, 1, 3, 0, 1)),
    194 => (23, (1, 1, 1, 4, 1, 1)),
    302 => (29, (1, 0, 1, 6, 2, 2)),
    350 => (31, (1, 0, 1, 6, 2, 3)),
    434 => (35, (1, 1, 1, 7, 2, 4)),
    590 => (41, (1, 0, 1, 9, 3, 6)),
    770 => (47, (1, 1, 1, 10, 3, 9)),
    974 => (53, (1, 0, 1, 13, 3, 12)),
    1202 => (59, (1, 1, 1, 13, 4, 16)),
)
# Source of each rule's degree and orbit structure.
const CITE = Dict(
    6 => "octahedral orbit structure of degree 3",
    14 => "octahedral orbit structure of degree 5",
    38 => "octahedral orbit structure of degree 9",
    146 => "octahedral orbit structure of degree 19",
    26 => "Lebedev & Laikov, Dokl. Math. 59(3) 477-481 (1999): degree 7",
    50 => "Lebedev, USSR Comput. Math. Math. Phys. 15(1) 44-51 (1975): degree 11",
    86 => "Lebedev, USSR Comput. Math. Math. Phys. 16(2) 10-24 (1976): degree 15",
    110 => "Lebedev, USSR Comput. Math. Math. Phys. 15(1) 44-51 (1975): degree 17",
    194 => "Lebedev, USSR Comput. Math. Math. Phys. 16(2) 10-24 (1976): degree 23",
    302 => "Lebedev, Sib. Math. J. 18(1) 99-107 (1977): degree 29",
    350 => "Lebedev & Laikov, Dokl. Math. 59(3) 477-481 (1999): degree 31",
    434 => "Lebedev & Laikov, Dokl. Math. 59(3) 477-481 (1999): degree 35",
    590 => "Lebedev & Skorokhodov, Russ. Acad. Sci. Dokl. Math. 45(3) 587-592 (1992): degree 41",
    770 => "Lebedev & Skorokhodov, Russ. Acad. Sci. Dokl. Math. 45(3) 587-592 (1992): degree 47",
    974 => "Lebedev & Skorokhodov, Russ. Acad. Sci. Dokl. Math. 45(3) 587-592 (1992): degree 53",
    1202 => "Lebedev, Dokl. Math. 50(2) 283-286 (1995): degree 59",
)

kinds(counts) = Int[kd for kd in 1:6 for _ in 1:counts[kd]]
pairs_ij(L) = Tuple{Int, Int}[(i, j) for j in 0:(L ÷ 6) for i in 0:((L - 6j) ÷ 4)]
nunknowns(counts) = sum(counts[k] * (1 + NPARAM[k]) for k in 1:6)

# Mean over the sphere of e2^i e3^j, exact; each value is computed once.
const MEANS = Dict{Tuple{Int, Int}, Rational{BigInt}}()
exact_mean(i, j) = get!(() -> exact_mean_uncached(i, j), MEANS, (Int(i), Int(j)))

function exact_mean_uncached(i, j)
    df(n) = n <= 0 ? big(1) : prod(big(1):2:big(2n - 1))   # (2n-1)!!
    num = Dict{NTuple{3, Int}, BigInt}()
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
    return s
end

# Orthonormal basis of the octahedral invariants under the sphere's mean: φ = C t for the monomials
# t = e2^i e3^j. The moment equations Σ v N t - mean = 0 are multiplied by C, which makes the Jacobian
# well conditioned; the roots are unchanged.
function orthobasis(prs)
    return setprecision(BigFloat, 512) do
        n = length(prs)
        G = [BigFloat(exact_mean(prs[a][1] + prs[b][1], prs[a][2] + prs[b][2])) for a in 1:n, b in 1:n]
        Matrix{Float64}(inv(cholesky(Symmetric(G)).L))
    end
end

# Every point and weight of a rule, sorted: the rule as a set, independent of how its orbits are
# labeled, ordered or parametrized.
function expand(ks, u::AbstractVector{T}) where {T}
    perms = ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))
    pts = Vector{NTuple{4, T}}()
    pos = 1
    for kd in ks
        v = u[pos]
        x = u[(pos + 1):(pos + NPARAM[kd])]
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
        seen = Set{NTuple{3, T}}()
        for p in perms, s in 0:7
            t = ntuple(d -> (isodd(s >> (d - 1)) ? -1 : 1) * sq[p[d]], 3)
            t in seen && continue
            push!(seen, t)
            push!(pts, (t[1], t[2], t[3], v))
        end
        pos += 1 + NPARAM[kd]
    end
    sort!(pts; by = q -> map(c -> round(Float64(c), digits = 8), q))
    return pts
end

function sameset(ks, a, b, tol)
    pa, pb = expand(ks, a), expand(ks, b)
    # Every point of one rule has a match in the other; no ordering of the points is assumed.
    return length(pa) == length(pb) && all(x -> any(y -> maximum(abs, collect(x) .- collect(y)) < tol, pb), pa)
end

# Searches the rule of `order` points with the orbit counts `counts` for at most `budget` seconds.
# Returns (ks, prs, solutions, starts, seconds); `solutions` is empty when none was found.
# A progress line that reaches the job log at once.
say(args...) = (println(args...); flush(stdout))

function solve_order(order, L, counts, budget)
    ks = kinds(counts)
    prs = pairs_ij(L)
    sum(counts[k] * SIZES[k] for k in 1:6) == order || error("orbit counts do not give $order points")
    nu, ne = nunknowns(counts), length(prs)
    say("order $order: degree $L, counts $counts, unknowns $nu, equations $ne")
    nu == ne || error("order $order: system is not square ($nu unknowns, $ne equations)")
    means = Float64[Float64(exact_mean(i, j)) for (i, j) in prs]
    C = orthobasis(prs)
    found = Vector{Vector{Float64}}()
    starts = 0
    last_new = 0
    t0 = time()
    # Each start has its own generator, so the result does not depend on the thread count. Starts run
    # in rounds; the rounds' candidates are merged in start order.
    round = 8 * Threads.nthreads()
    while starts < MAXSTARTS && time() - t0 < budget && length(found) < 2 && (isempty(found) || starts - last_new < PATIENCE)
        cand = [Float64[] for _ in 1:round]
        Threads.@threads for k in 1:round
            u0 = randomstart(Xoshiro(SEED + 100_000 * order + starts + k), ks)
            u, c = lm(ks, prs, means, C, u0, LMITERATIONS)
            c < 1.0e-8 || continue
            u = try
                newton(ks, prs, means, u, 1.0e-15, 60)
            catch
                continue
            end
            a = admissible(ks, u)
            isempty(a) && continue
            F, _ = residual_jacobian(ks, prs, means, a)
            maximum(abs, F) < 1.0e-12 || continue
            cand[k] = a
        end
        for k in 1:round
            a = cand[k]
            isempty(a) && continue
            any(f -> sameset(ks, f, a, 1.0e-4), found) && continue
            push!(found, a)
            last_new = starts + k
            say("  start $(starts + k): solution $(length(found))")
        end
        starts += round
    end
    seconds = time() - t0
    say("  $(length(found)) distinct admissible solution(s) in $starts starts, $(Base.round(seconds; digits = 1)) s on $(Threads.nthreads()) threads")
    return ks, prs, found, starts, seconds
end

function polish(ks, prs, u)
    return setprecision(BigFloat, PRECISION) do
        means = BigFloat[BigFloat(exact_mean(i, j)) for (i, j) in prs]
        ub = newton(ks, prs, means, BigFloat.(u), big"1e-70", 60)
        F, _ = residual_jacobian(ks, prs, means, ub)
        res = maximum(abs, F)
        res < big"1e-60" || error("polished residual $res not below 1e-60")
        ub, res
    end
end

# 30 significant digits.
fmt(x) = setprecision(() -> @sprintf("%.29e", x), BigFloat, PRECISION)

# (a, b) of an orbit for orbit_points!: kind 4 (a,a,b), 5 (a,b,0), 6 (a,b,c).
function orbit_ab(kd, x)
    T = eltype(x)
    return kd == 4 ? (sqrt(x[1]), sqrt(1 - 2x[1])) :
        kd == 5 ? (sqrt(x[1]), sqrt(1 - x[1])) :
        kd == 6 ? (sqrt(x[1]), sqrt(x[2])) : (zero(T), zero(T))
end

function fragment(order, L, ks, ub, note)
    io = IOBuffer()
    println(io, "# degree $order $L")
    println(io, "    # $(CITE[order])")
    isempty(note) || println(io, "    # $note")
    println(io, "    $order => [")
    pos = 1
    for kd in ks
        v = ub[pos]
        x = ub[(pos + 1):(pos + NPARAM[kd])]
        a, b = setprecision(() -> orbit_ab(kd, x), BigFloat, PRECISION)
        println(io, "        ($kd, \"$(fmt(a))\", \"$(fmt(b))\", \"$(fmt(v))\"),")
        pos += 1 + NPARAM[kd]
    end
    println(io, "    ],")
    return String(take!(io))
end

function solve(args)
    out = args[1]
    spec = split(args[2], ':')
    order = parse(Int, spec[1])
    L, counts = ROWS[order]
    length(spec) == 2 && (counts = Tuple(parse.(Int, split(spec[2], ','))))
    budget = parse(Float64, get(ENV, "LEBEDEV_BUDGET", "3600"))
    ks, prs, found, starts, seconds = solve_order(order, L, counts, budget)
    if isempty(found)
        say("order $order: NOT REACHED in $starts starts, $(Base.round(seconds; digits = 1)) s (counts $counts)")
        exit(3)
    end
    polished = [polish(ks, prs, u)[1] for u in found]
    # Several admissible rules can share an orbit structure; the stored one is the first that the
    # seeded search found, which does not depend on the thread count.
    ratios = [maximum(ub[orbit_positions(ks)]) / minimum(ub[orbit_positions(ks)]) for ub in polished]
    say("  $(length(polished)) distinct rule(s); largest/smallest weight $(Float64.(ratios))")
    note = length(polished) == 1 ? "" : "more than one admissible rule has this orbit structure; this is the first found by the seeded search"
    write(out, fragment(order, L, ks, polished[1], note))

    say("wrote $out")
    return nothing
end

function merge_fragments(args)
    out = args[1]
    texts = Dict{Int, String}()
    degrees = Dict{Int, Int}()
    for f in args[2:end]
        text = read(f, String)
        m = match(r"^# degree (\d+) (\d+)\n", text)
        isnothing(m) && error("$f is not a fragment")
        degrees[parse(Int, m[1])] = parse(Int, m[2])
        texts[parse(Int, m[1])] = text[(length(m.match) + 1):end]
    end
    orders = sort(collect(keys(texts)))
    io = IOBuffer()
    println(io, "# Octahedral orbit tables of the Lebedev-type quadrature rules, order = number of points.")
    println(io, "# Computed by QuantumEngine/test/scans/lebedev_solve.jl: Levenberg–Marquardt from seeded random")
    println(io, "# starts (seed $SEED + 100000 order + start index, Xoshiro) on the octahedral moment equations,")
    println(io, "# polished by Newton's method in $PRECISION-bit BigFloat to a residual below 1e-60. Each orbit is")
    println(io, "# (kind, a, b, v): kind 1 (1,0,0), 2 (1,1,0)/√2, 3 (1,1,1)/√3, 4 (a,a,b), 5 (a,b,0), 6 (a,b,c),")
    println(io, "# c = √(1-a²-b²); v is the weight of each point of the orbit, the weights of a rule sum to 1.")
    println(io, "# The orbits of each kind are sorted by their parameters.")
    println(io, "# Values: 30 significant digits. License: MIT, with the package.")
    println(io, "const LEBEDEV_DEGREE = Dict{Int,Int}(")
    for o in orders
        println(io, "    $o => $(degrees[o]),")
    end
    println(io, ")")
    println(io)
    println(io, "const LEBEDEV_ORBITS = Dict{Int,Vector{Tuple{Int,String,String,String}}}(")
    for o in orders
        print(io, texts[o])
    end
    println(io, ")")
    write(out, take!(io))
    println("wrote $out")
    return nothing
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    mode = ARGS[1]
    mode == "solve" ? solve(ARGS[2:end]) : mode == "merge" ? merge_fragments(ARGS[2:end]) : error("unknown mode $mode")
end
