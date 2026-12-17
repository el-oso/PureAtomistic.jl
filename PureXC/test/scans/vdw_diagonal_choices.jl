# Treatments of the vdW-DF1 diagonal on molecular grids: the order-0 energy E = (1/2) Σ_ij W_i W_j Φ_ij,
# W = w n, with the same pair sum Σ_{i<j} and five treatments of the singular j = i term (and, for the
# last, of close pairs):
#
#   a: Φ_ii = the average of φ over the cell;
#   b: Φ_ii = 0;
#   c: Φ_ii = φ(D, D), D = q_i α h_i with the cell size h_i = w_i^(1/3): the kernel at the separation α h_i;
#   d: singularity subtraction. φ(d, d′) = −(2/π) ln(d + d′) + G(d + d′, w) with G analytic ([D04] Eqs.
#      (14)-(16); the small-argument form of `specs/nlc/vdw_df.md` section 6), and d + d′ = R (q_i + q_j),
#      so φ = s + r with the spike s = −(2/π) ln R and the remainder r = G(R(q_i + q_j), w) −
#      (2/π) ln(q_i + q_j), which is bounded and smooth at R = 0. The remainder takes part in the sum as
#      it is, with r_ii = G(0, 0) − (2/π) ln 2q_i on the diagonal. The spike is replaced by its average over
#      the balls of volume w_i and w_j: for pairs closer than 4 max(a_i, a_j) (a = ball radius) s(R_ij)
#      becomes the mean of the two ball averages, and on the diagonal s_ii becomes −(2/π)(ln a_i − 1/3),
#      the average of ln r over the ball of radius a. The average of ln |x − y| over a sphere of radius ρ
#      is ((R + ρ)² ln(R + ρ) − (R − ρ)² ln |R − ρ|)/(4 R ρ) − 1/2 at R = |x|; the ball average
#      integrates it over ρ with the weight 3ρ²/a³ (8-point Gauss-Legendre).
#
# Commands (run from the repository root):
#
#     julia -t4 --project=PureXC/test PureXC/test/scans/vdw_diagonal_choices.jl check
#         `test_signatures` of the functions below.
#     julia -t4 --project=PureXC/test PureXC/test/scans/vdw_diagonal_choices.jl run NRAD NANG
#         appends `nrad nang points h E_a E_b E_c0.3 E_c0.5 E_c1.0 E_d t_pairs t_pairs_d t_a t_c` to
#         `data/vdw_diagonal_choices.txt`: wall times in seconds of the threaded pair sum without and with the
#         close-pair spike averages, and of the single-threaded O(N) diagonal of a and of c.
module VdWDiagonalChoices

using PureXC, Printf
using StrictMode: @strict_policy
using StrictModeTest: test_signatures, StrictMode as TestStrictMode
include(joinpath(@__DIR__, "..", "..", "bench", "nlc_grid.jl"))

const DATA = joinpath(@__DIR__, "data", "vdw_diagonal_choices.txt")
const ALPHAS = (0.3, 0.5, 1.0)
const CUT = 4.0
const GL_X = (0.14887433898163122, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717)
const GL_W = (0.29552422471475287, 0.26926671930999635, 0.21908636251598204, 0.1494513491505806, 0.06667134430868814)
const TWO_OVER_PI = 2 / π

struct Points
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    W::Vector{Float64}   # w n
    q::Vector{Float64}   # q0
    w::Vector{Float64}   # cell volume
end

function points(grid::NLCGrid.Grid)
    term = PureXC.vdw_df1()
    keep = findall(>=(term.density), grid.n)
    q = [PureXC._vdw_q0(term, grid.n[i], grid.sigma[i]) for i in keep]
    return Points(grid.r[1, keep], grid.r[2, keep], grid.r[3, keep], grid.w[keep] .* grid.n[keep], q, grid.w[keep])
end

ball_radius(w::Float64) = cbrt(3 * w / (4 * π))

# The average of ln |x − y| over y in the sphere of radius ρ at distance R from its centre.
function sphere_log(R::Float64, ρ::Float64)
    R < 1.0e-12 * ρ && return log(ρ)
    p = (R + ρ)^2 * log(R + ρ)
    m = abs(R - ρ)
    q = m == 0 ? 0.0 : m^2 * log(m)
    return (p - q) / (4 * R * ρ) - 0.5
end

# The average of ln |x − y| over the ball of radius a, at distance R from its centre.
function ball_log(R::Float64, a::Float64)
    s = 0.0
    for i in eachindex(GL_X), sgn in (-1.0, 1.0)
        ρ = a / 2 * (1 + sgn * GL_X[i])
        s += a / 2 * GL_W[i] * 3 * ρ^2 / a^3 * sphere_log(R, ρ)
    end
    return s
end

# G(0, 0) = lim φ(d, d) + (2/π) ln 2d.
function g00()
    d = 1.0e-9
    return PureXC.vdw_kernel(PureXC.VDW_KERNEL_TABLE, d, d).phi + TWO_OVER_PI * log(2d)
end

kernel(d1::Float64, d2::Float64) = PureXC.vdw_kernel(PureXC.VDW_KERNEL_TABLE, d1, d2).phi

# Σ_{j>i} W_j φ_ij for each i, and for the spike-average correction of d: Σ_{j>i} W_j (s̄_ij − s_ij).
function pair_rows(p::Points, with_spike::Bool)
    N = length(p.W)
    rows = zeros(N)
    spike = zeros(N)
    amax = [ball_radius(w) for w in p.w]
    Threads.@threads :dynamic for i in 1:N
        acc = 0.0
        sp = 0.0
        for j in (i + 1):N
            dx = p.x[i] - p.x[j]
            dy = p.y[i] - p.y[j]
            dz = p.z[i] - p.z[j]
            R = sqrt(dx * dx + dy * dy + dz * dz)
            acc += p.W[j] * kernel(R * p.q[i], R * p.q[j])
            if with_spike && R < CUT * max(amax[i], amax[j])
                sbar = (ball_log(R, amax[i]) + ball_log(R, amax[j])) / 2
                sp += p.W[j] * (-TWO_OVER_PI) * (sbar - log(R))
            end
        end
        rows[i] = acc
        spike[i] = sp
    end
    return rows, spike
end

# The cell average Φ_ii = 3 M(D)/D³ of φ(d, d) over the sphere of volume w at q, D = q a, (4π/3) a³ = w,
# M(D) = ∫₀^D d² φ(d, d) dd. With g(d) = φ(d, d) + (2/π) ln 2d analytic, M = ∫₀^D d² g dd -
# (2/π) D³ (ln(2D)/3 - 1/9) (10-point Gauss-Legendre per panel). Above D = 24 the sum rule
# ∫₀^∞ d² φ(d, d) dd = 0 and the asymptote give Φ = C/(2 D⁶) with C = 12 (4π/9)³.
const EDGES = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 24.0)

function cell_diagonal(D::Float64)
    integral = 0.0
    for p in 1:(length(EDGES) - 1)
        lo = EDGES[p]
        lo < D || break
        hi = min(EDGES[p + 1], D)
        half = (hi - lo) / 2
        for i in eachindex(GL_X), sgn in (-1.0, 1.0)
            d = lo + half * (1 + sgn * GL_X[i])
            integral += half * GL_W[i] * d * d * (kernel(d, d) + TWO_OVER_PI * log(2d))
        end
    end
    return integral - TWO_OVER_PI * D^3 * (log(2D) / 3 - 1 / 9)
end

function cell_average(w::Float64, q::Float64)
    D = q * ball_radius(w)
    D >= 24.0 && return 12 * (4π / 9)^3 / (2 * D^6)
    return 3 * cell_diagonal(D) / D^3
end

# Σ_i W_i² Φ_ii /2 for the diagonal Φ_ii of a (the cell average) and of c.
function diagonal_a(p::Points)
    E = 0.0
    for i in eachindex(p.W)
        Φ = cell_average(p.w[i], p.q[i])
        E += p.W[i]^2 * Φ / 2
    end
    return E
end

function diagonal_c(p::Points, α::Float64)
    E = 0.0
    for i in eachindex(p.W)
        D = p.q[i] * α * cbrt(p.w[i])
        E += p.W[i]^2 * kernel(D, D) / 2
    end
    return E
end

# Σ_i W_i² Φ_ii /2 for d: r_ii + the ball average of the spike.
function diagonal_d(p::Points)
    G = g00()
    E = 0.0
    for i in eachindex(p.W)
        a = ball_radius(p.w[i])
        Φ = G - TWO_OVER_PI * log(2 * p.q[i]) - TWO_OVER_PI * (log(a) - 1 / 3)
        E += p.W[i]^2 * Φ / 2
    end
    return E
end

function run_one(nrad::Int, nang::Int)
    grid = NLCGrid.molecular_grid(; nrad, nang)
    p = points(grid)
    t_pairs = @elapsed (rows, _) = pair_rows(p, false)
    t_pairs_d = @elapsed (_, spike) = pair_rows(p, true)
    Eb = sum(p.W[i] * rows[i] for i in eachindex(p.W))
    t_a = @elapsed Ea_diag = diagonal_a(p)
    t_c = @elapsed Ec = ntuple(k -> diagonal_c(p, ALPHAS[k]), Val(3))
    Ed = Eb + diagonal_d(p) + sum(p.W[i] * spike[i] for i in eachindex(p.W))
    hm = sort(p.w)[length(p.w) ÷ 2]
    open(DATA, "a") do io
        @printf(io, "%d %d %d %.10e %.17g %.17g %.17g %.17g %.17g %.17g %.4g %.4g %.4g %.4g\n", nrad, nang, length(p.W), cbrt(hm), Eb + Ea_diag, Eb, Eb + Ec[1], Eb + Ec[2], Eb + Ec[3], Ed, t_pairs, t_pairs_d, t_a, t_c)
    end
    return nothing
end

function check()
    sigs = Tuple[
        (sphere_log, (Float64, Float64)), (ball_log, (Float64, Float64)), (ball_radius, (Float64,)), (g00, ()),
        (kernel, (Float64, Float64)), (pair_rows, (Points, Bool)), (diagonal_a, (Points,)), (cell_average, (Float64, Float64)), (cell_diagonal, (Float64,)), (diagonal_c, (Points, Float64)),
        (diagonal_d, (Points,)), (points, (NLCGrid.Grid,)),
    ]
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    n = TestStrictMode.nfailures(fs)
    println("test_signatures failures: ", n)
    return n
end

@strict_policy (:typestable, :noboxing)

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    cmd = ARGS[1]
    cmd == "check" && exit(VdWDiagonalChoices.check() == 0 ? 0 : 1)
    cmd == "run" && VdWDiagonalChoices.run_one(parse(Int, ARGS[2]), parse(Int, ARGS[3]))
end
