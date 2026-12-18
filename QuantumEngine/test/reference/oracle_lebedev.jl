# The oracle's L110 and L302 angular tables (`dft/lebedev.rs`), transcribed for tests only: the
# parameters as the oracle lists them, and the oracle's orbit generators in its own point order.
# `:be9ed6b` and `:var"8871d5f1"` are the two oracle commits whose tables differ. Weights are
# normalized to 4π, as the oracle's are; the oracle evaluates `√(1 − 2a²)` and its relatives in
# Float64, and so does `oracle_lebedev`.
@testmodule OracleLebedev begin
    using StrictMode: @strict_policy

    export oracle_lebedev, oracle_lebedev_defect

    const FOUR_PI = 4 * π
    const Pt = NTuple{3, Float64}
    # π to 256 bits as an exact rational: the defect sums are exact, so only the table is measured.
    const Q = Rational{BigInt}
    const FOUR_PI_Q = 4 * Q(big(π))

    gen_a1() = Pt[(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)]

    function gen_a2(a::Float64)
        pts = Pt[]
        for sx in (-1.0, 1.0), sy in (-1.0, 1.0), sz in (-1.0, 1.0)
            push!(pts, (sx * a, sy * a, sz * a))
        end
        return pts
    end

    gen_b(a::Float64, b::Float64) = Pt[
        (a, b, 0.0), (-a, b, 0.0), (a, -b, 0.0), (-a, -b, 0.0),
        (b, a, 0.0), (-b, a, 0.0), (b, -a, 0.0), (-b, -a, 0.0),
        (a, 0.0, b), (-a, 0.0, b), (a, 0.0, -b), (-a, 0.0, -b),
        (b, 0.0, a), (-b, 0.0, a), (b, 0.0, -a), (-b, 0.0, -a),
        (0.0, a, b), (0.0, -a, b), (0.0, a, -b), (0.0, -a, -b),
        (0.0, b, a), (0.0, -b, a), (0.0, b, -a), (0.0, -b, -a),
    ]

    gen_d(a::Float64, b::Float64) = Pt[
        (a, a, b), (a, -a, b), (-a, a, b), (-a, -a, b),
        (a, a, -b), (a, -a, -b), (-a, a, -b), (-a, -a, -b),
        (a, b, a), (a, -b, a), (-a, b, a), (-a, -b, a),
        (a, b, -a), (a, -b, -a), (-a, b, -a), (-a, -b, -a),
        (b, a, a), (b, a, -a), (b, -a, a), (b, -a, -a),
        (-b, a, a), (-b, a, -a), (-b, -a, a), (-b, -a, -a),
    ]

    function gen_c(a::Float64, b::Float64, c::Float64)
        pts = Pt[]
        for (p, q, r) in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a))
            for sx in (-1.0, 1.0), sy in (-1.0, 1.0), sz in (-1.0, 1.0)
                push!(pts, (sx * p, sy * q, sz * r))
            end
        end
        return pts
    end

    # The weight (over 4π) of the 6- and 8-point orbits; the orbit rows (a, weight) of the types
    # the oracle generates with `gen_d` and `gen_b`, and (a, b, weight) with `gen_c`. `d_first` is
    # whether the oracle adds its `gen_d` rows before its `gen_b` rows.
    struct Table
        a1::Float64
        a2::Float64
        d::Vector{Tuple{Float64, Float64}}
        b::Vector{Tuple{Float64, Float64}}
        c::Vector{Tuple{Float64, Float64, Float64}}
        d_first::Bool
    end

    const NO_C = Tuple{Float64, Float64, Float64}[]
    const NO_D = Tuple{Float64, Float64}[]
    const C302 = [
        (0.2510034751770465, 0.8000727494073952, 0.3571540554273387e-2),
        (0.1233548532583327, 0.4127724083168531, 0.3392312205006170e-2),
    ]

    const TABLES = Dict{Tuple{Symbol, Int}, Table}(
        (:be9ed6b, 110) => Table(
            0.3828270494937162e-2, 0.9793737512487512e-2, NO_D,
            [
                (0.1851156353447362, 0.8211737283191142e-2), (0.4950341775791724, 0.9595471336070624e-2),
                (0.4783690288121502, 0.9694996361663456e-2), (0.6904210483822922, 0.9942814891177651e-2),
            ],
            NO_C, false,
        ),
        (:be9ed6b, 302) => Table(
            0.8545911725128148e-3, 0.3599119285025571e-2,
            [(0.2644152887060663, 0.2982344963171804e-2), (0.5718955891878961, 0.3600820932216460e-2)],
            [
                (0.3515640345570105, 0.3449788424305883e-2), (0.6566329410219612, 0.3604822601419882e-2),
                (0.4729054132581005, 0.3576729661743367e-2), (0.9618308522614784, 0.2352101413689164e-2),
                (0.2219645236294178, 0.3108953122413675e-2), (0.7011766416089545, 0.3650045807677255e-2),
            ],
            C302, false,
        ),
        (:var"8871d5f1", 110) => Table(
            0.3828270494937162e-2, 0.9793737512487512e-2,
            [
                (0.1851156353447362, 0.8211737283191142e-2), (0.6904210483822922, 0.9942814891177651e-2),
                (0.3956894730559419, 0.9595471336070624e-2),
            ],
            [(0.4783690288121502, 0.9694996361663456e-2)],
            NO_C, true,
        ),
        (:var"8871d5f1", 302) => Table(
            0.8545911725128148e-3, 0.3599119285025571e-2,
            [
                (0.3515640345570105, 0.3449788424305883e-2), (0.6566329410219612, 0.3604822601419882e-2),
                (0.4729054132581005, 0.3576729661743367e-2), (0.9618308522614784e-1, 0.2352101413689164e-2),
                (0.2219645236294178, 0.3108953122413675e-2), (0.7011766416089545, 0.3650045807677255e-2),
            ],
            [(0.2644152887060663, 0.2982344963171804e-2), (0.5718955891878961, 0.3600820932216460e-2)],
            C302, true,
        ),
    )

    function add!(pts::Vector{Pt}, w::Vector{Float64}, P::Vector{Pt}, v::Float64)
        append!(pts, P)
        append!(w, fill(FOUR_PI * v, length(P)))
        return nothing
    end

    function add_d!(pts, w, rows)
        for (a, v) in rows
            add!(pts, w, gen_d(a, sqrt(1.0 - 2.0 * a * a)), v)
        end
        return nothing
    end

    function add_b!(pts, w, rows)
        for (a, v) in rows
            add!(pts, w, gen_b(a, sqrt(1.0 - a * a)), v)
        end
        return nothing
    end

    """
        oracle_lebedev(commit, npoints) -> (x, y, z, w)

    The oracle's Lebedev rule of `npoints` (110 or 302) at `commit` (`:be9ed6b` or `:var"8871d5f1"`):
    four vectors in the oracle's point order, weights summing to 4π. At `:be9ed6b` the rows its
    source feeds to `gen_b` are listed under `b` and those it feeds to `gen_d` under `d`.
    """
    function oracle_lebedev(commit::Symbol, npoints::Int)
        t = TABLES[(commit, npoints)]
        pts = Pt[]
        w = Float64[]
        add!(pts, w, gen_a1(), t.a1)
        add!(pts, w, gen_a2(1.0 / sqrt(3.0)), t.a2)
        if t.d_first
            add_d!(pts, w, t.d)
            add_b!(pts, w, t.b)
        else
            add_b!(pts, w, t.b)
            add_d!(pts, w, t.d)
        end
        for (a, b, v) in t.c
            add!(pts, w, gen_c(a, b, sqrt(1.0 - a * a - b * b)), v)
        end
        length(pts) == npoints || error("oracle_lebedev: $(length(pts)) points, expected $npoints")
        return Float64[p[1] for p in pts], Float64[p[2] for p in pts], Float64[p[3] for p in pts], w
    end

    # (2k − 1)!! with (−1)!! = 1.
    function dfact(k::Int)
        r = BigInt(1)
        for m in 1:2:(2k - 1)
            r *= m
        end
        return r
    end

    # ∫ xⁱ yʲ zᵏ dΩ over the unit sphere, for the total measure 4π.
    function monomial_integral(i::Int, j::Int, k::Int)
        (isodd(i) || isodd(j) || isodd(k)) && return zero(Q)
        n = i + j + k
        return FOUR_PI_Q * (dfact(i ÷ 2) * dfact(j ÷ 2) * dfact(k ÷ 2)) // dfact(n ÷ 2 + 1)
    end

    """
        oracle_lebedev_defect(x, y, z, w, degree) -> (sum_error, by_degree)

    `Σw − 4π` and, for each total degree `0:degree`, the largest `|Σ w xⁱ yʲ zᵏ − ∫ xⁱ yʲ zᵏ dΩ|` over
    the even monomials of that degree, as `Rational{BigInt}`: the Float64 table is summed exactly,
    so the numbers measure the table and not the summation.
    """
    function oracle_lebedev_defect(x, y, z, w, degree::Int)
        (axes(x) == axes(y) && axes(y) == axes(z) && axes(z) == axes(w)) ||
            throw(DimensionMismatch("oracle_lebedev_defect: x, y, z and w must share axes"))
        X = Q[Q(v) for v in x]
        Y = Q[Q(v) for v in y]
        Z = Q[Q(v) for v in z]
        W = Q[Q(v) for v in w]
        by = zeros(Q, degree + 1)
        for i in 0:2:degree, j in 0:2:(degree - i), k in 0:2:(degree - i - j)
            s = zero(Q)
            for p in eachindex(W)
                s += W[p] * X[p]^i * Y[p]^j * Z[p]^k
            end
            d = i + j + k
            e = abs(s - monomial_integral(i, j, k))
            e > by[d + 1] && (by[d + 1] = e)
        end
        total = zero(Q)
        for p in eachindex(W)
            total += W[p]
        end
        return total - FOUR_PI_Q, by
    end

    @strict_policy (:typestable, :noboxing)
end
