# The SCAN risks measured before the functionals are written: the switching function f of
# `specs/mgga/mgga_x_scan.md` (E5) and `mgga_c_scan.md` (E2) and its branch-free form, the tails of
# F_x, the range of α, Float32 intermediates, the τ seed of a skewed polarized split, the reference
# libraries, and plain kernels of both functionals. Not run by the test suite. Run from a session
# in the bench environment:
#
#     include("PureXC/test/scans/scan_switch.jl")
#     step1(); step2(Float64, Val(10)); step2(Float32, Val(7))
#     step3_gx(); step3_terms(Float64, Val(10)); step3_terms(Float32, Val(7))
#     step3_alpha(Float64, Val(10)); step3_alpha(Float32, Val(7)); step3_f32()
#     step4()
#     step5()          # PUREXC_LIBXC_LIB (Libxc 7.0.0 built as the bench's) and PUREXC_RUSTXC_LIB set
#     step6_ir()       # at the default --check-bounds
#
# The functionals below follow the specs' equations and PureXC rules with the switch in the form
# `scan_switch` (one series division by a denominator replaced by 1 where cut = !(q₀ ≤ X), one
# fast_exp of −ifelse(cut, 0, q), X = 200 in Float64 and 85 in Float32). At the specs' section 9
# rows (orders 0–2, both spins) they agree with Libxc 7.0.0 to 2.1e-13 (scan_x) and 4.5e-13
# (scan_c) in 512-bit BigFloat, and reproduce the specs' PureXC values of the cap and of rule 6.
# Measured on Apple M6, Julia 1.13.5.
#
# Step 1, f in 512-bit BigFloat at q = X (the band edges X/(X + c₁) and 1 + c₂/X):
#
#                   k ≤ 2     k ≤ 6     k = 7     k = 8     k = 9     k = 10    max k ≤ 10
#   f_x X=200 left  5.0e-78   5.8e-59   3.3e-54   1.8e-49   1.0e-44   5.6e-40   5.6e-40
#   f_x X=200 right 4.3e-78   2.3e-59   1.1e-54   5.0e-50   2.3e-45   1.1e-40   1.1e-40
#   f_x X=85  left  1.4e-29   1.5e-13   1.4e-9    1.3e-5    0.11      9.7e2
#   f_x X=85  right 1.2e-29   5.6e-14   4.3e-10   3.2e-6    2.4e-2    1.7e2
#   f_c X=200 left  5.4e-78   7.4e-59   4.3e-54   2.5e-49   1.5e-44   8.4e-40   8.4e-40
#   f_c X=200 right 6.8e-79   3.0e-61   7.5e-57   1.9e-52   4.5e-48   1.1e-43   1.1e-43
#   f_c X=85  left  1.6e-29   1.9e-13   1.9e-9    1.8e-5    0.16      1.5e3
#   f_c X=85  right 1.9e-30   7.3e-16   3.0e-12   1.2e-8    4.6e-5    0.17
#
# These reproduce the specs' numbers (rule 6 and 9, and both "Float32" paragraphs). The condition
# κ_k = |α f^(k+1)/f^(k)| of the k-th α-derivative, k = 0…10 (range over k):
#   f_x: edges at X = 200 4.5e4–6.0e4; at X = 85 6.8e3–1.1e4; α = 0.9: 13–200; 0.97: 84–720;
#        0.99: 4.4e3–6.6e3; 1.005: 2.8e4–3.2e4; 1.01: 5.9e3–8.1e3; 1.02: 7.7e2–2.0e3
#   f_c: edges at X = 200 2.4e4–6.3e4; at X = 85 3.7e3–1.1e4; α = 0.9: 12–150; 0.97: 20–2.8e3;
#        0.99: 4.2e3–6.3e3; 1.005: 5.6e4–6.0e4; 1.01: 1.3e4–1.5e4; 1.02: 2.7e3–3.8e3
# So a relative error δ of α reaches the derivatives of f near the band edges multiplied by up to
# 6e4 (f itself is below 1e-36 there).
#
# Step 2, the switch as a series in α at α₀ + h·t with h = max(α₀ + 5s²/3, 1), s ∈ {0, 1, 10} (the τ
# seed scale through α), at α = 1, 1 ± 1e-12, each band edge × (1 ± 1e-9) and 50 values toward each
# edge from each side (δ from 1e-1 to 1e-15, 1e-7 in Float32), against BigFloat with the cut decided
# in the evaluation type. err/eps is relative to the coefficient; κ_q is its componentwise condition
# in the coefficients of q.
#
#                       evaluations  cut   fast_exp argument  non-finite  max err/(eps(1 + κ_q))
#   Float64 f_x 0–10        609      285    [−200, −0]           0          18.5
#   Float64 f_c 0–10        609      285    [−200, −0]           0          23.6
#   Float32 f_x 0–7         591      252    [−85, −0]            0          3.9
#   Float32 f_c 0–7         588      264    [−85, −0]            0          4.6
#
# Every coefficient is `== 0` at every cut point. Rejected forms, on the same points: both branch
# series evaluated and then selected gives non-finite unselected coefficients at 10 and 7 points
# (Float64 f_x, f_c) and 282 and 336 (Float32), and exponential arguments outside the domain at 15
# to 390 points; the form without the value-level cut gives non-finite unselected coefficients at 6,
# 4, 70 and 67 points (α = 1 included) and arguments outside the domain at every cut point.
#
# Step 3. g_x without rule 7 at the σ floor, n = 1e3, restricted, order 10: 136 of 286 scaled
# coefficients non-finite (132 NaN): a₁p^(−1/4) at p = 2.6e-50 has non-finite coefficients from
# order 6 and exp(−a₁p^(−1/4)) underflows to 0, so PureTaylor reaches 0 × Inf. With rule 7: none.
# The b₄ and b₃ terms, each a series in its own variable at its value: uncut at u = 200 (Float64)
# and 85 (Float32) the discarded part is at most 7.1e-69 and 1.4e-67 (Float64), 5.5e-26 and 2.2e-25
# (Float32) of the reference coefficient; uncut beyond the exponential's domain the series is
# non-finite (Float64, u = 745.2) or silently wrong (Float32, u = 170: 2.2e17 and 5.3e17 relative).
# α up to floatmax: every scaled coefficient of scan_x and scan_c (restricted, s ∈ {0, 1},
# n ∈ {3e-15, 1e-10, 1, 1e3}) is finite until the scaled coefficient of α itself overflows, about
# α > floatmax/5.4 (Float64, order 10), floatmax/4.4 (Float32, order 7), floatmax/2.2 (order 2): no
# limit below τ's own range at n ≤ 1, and at n = 1e3 the first non-finite α is 1e302 (Float64) and
# 1e33 (Float32), where τ = α τ_unif still fits. Float32 orders 0–2 over the meta-GGA oracle grid
# (points above the Float32 thresholds): scan_x restricted 64452 points, none non-finite; polarized
# 257715 points, 4809 non-finite, every one with an exact output above floatmax(Float32); scan_c
# restricted and polarized, none. No intermediate overflow where the exact outputs are in range.
#
# Step 4, one scan_x channel at order 10, n_α, n_β ∈ {1.0000001e-15, 1e-10, 1e-5, 1e-2, 1, 1e3},
# s_σ ∈ {0, 0.3}, τ = (1e-20, 2), (2, 1e-20), (1e-20, 1e6·τ_unif(n_β)), the density and σ_σσ seeded
# per channel as `_exchange_seed_scales` does:
#   shared τ seed max(τα + τβ, τ_unif(n), floatmin): 2 channel series non-finite (n = (1.0000001e-15,
#     1e3), τ = (1e-20, 1e6·τ_unif(1e3)), α channel, first at ∂τα^10); largest scaled coefficient
#     4.2e259; largest relative error of an entry above 1e-12 of the largest, 1.7e-10
#   per-channel τ seed max(τ_σ, τ_unif,σ(n_σ), floatmin): none non-finite; largest 7.0e13; 3.8e-12
# With σ_σσ seeded at the total density instead (the layer's default), 48 channel series are
# non-finite in the σ direction at orders 7–9 for a nearly empty channel.
#
# Step 5. `xc_funcs.h` has no SCAN exchange-correlation id (only hybrids such as SCAN0 and the
# r2SCAN hybrids). mgga_x_scan (263) and mgga_c_scan (267): "available" at orders 0, 1, 2 for one
# and two spins in Libxc 7.0.0 (C functions and Libxc.jl, derivatives [0, 1, 2]) and in rustxc
# 7.1.2. Section 9 rows, the largest relative difference per field at the point (orders 0–1: at most
# 1.9e-13 between the libraries in every row):
#   scan_x restricted row 1: rustxc v2sigma2 0.0, Libxc 1.4633202123982172e18 (BigFloat agrees with
#     Libxc); row 3 (cap borderline): rustxc v2sigma2 1.5712, v2rhotau 0.12613, Libxc 3.1423 and
#     0.074016 (BigFloat with Libxc); polarized row 2: v2sigma2_ββ 3.24923e6 against 3.25185e6
#     (8.0e-4; BigFloat with Libxc)
#   scan_c restricted row 1: rustxc v2sigma2 0.0 (Libxc −7.12e18), v2tau2 1.01267e6 (1.06595e6);
#     row 3: v2sigma2 −1.06938 (−2.13870), v2tau2 −0.086234 (−0.56195); polarized row 2: v2rhotau
#     1.65e-5 (BigFloat with Libxc)
#   Libxc against BigFloat: at most 4.5e-13 over every row.
# On the oracle grid (points above the thresholds; points with an entry differing by more than 1e-6
# of its field maximum, Libxc against rustxc): scan_x restricted 64452 points, zk/vrho/vsigma/vtau
# 0, order-2 fields 28062–38757; polarized 258593 points, vrho 878, order-2 127138–167787; scan_c
# restricted zk 19485, first-order 15138–22572, order-2 26019–36810; polarized zk 78802, first-order
# 63254–89703, order-2 107077–195179. At the worst points BigFloat agrees with Libxc (≤ 4.5e-10)
# and differs from rustxc (up to 1.4e10). A measured disagreement of the two libraries.
#
# Step 6, the plain kernels below (`step6_ir`): every point loop of both functionals, both spins,
# orders 0–2, has a vector body of 2 doubles or 4 floats and calls nothing. That holds because
# PureTaylor declares its products with a scalar, `r / a` and `_scaled_nilpotent` `@inline`; left to
# the compiler, the order-2 loops of scan_c polarized (both types) and restricted (Float32) call
# `/(::Real, ::Taylor)` (−b₁c/(1 + b₂c√r_s + b₃c r_s)), `*` with a scalar (c₁c·α and s·e in the
# switch) and `_scaled_nilpotent` (its exponential), and stay scalar.
#
# Step 6, time: the plain kernels (no input validation, so a lower bound on the cell's time)
# against Libxc 7.0.0 (built as the bench's Libxc, through its C functions) and rustxc 7.1.2, on
# 10^6 points drawn as the bench draws a cell (seed `cell_seed` at positions 21 and 22 of the
# functional list; the Float32 points those above the Float32 thresholds), the references in
# Float64 on the same points. One-thread child per arm per round, 3 rounds, arm order rotating;
# Apple M6, Julia 1.13.5. ns per point of the kernel (median), and speed-up (reference/kernel)
# median [min, max] over the rounds:
#
#   cell                      ns/pt   Libxc               rustxc
#   scan_x restricted 0 F64    10.1   2.49 [2.48, 2.57]    5.60 [5.56, 5.60]
#   scan_x restricted 1 F64    21.5   1.61 [1.60, 1.68]    2.63 [2.61, 2.63]
#   scan_x restricted 2 F64    41.0   2.60 [2.60, 2.73]   23.34 [23.33, 23.36]
#   scan_x restricted 0 F32     3.8   6.66 [6.64, 6.90]   15.09 [15.07, 15.16]
#   scan_x restricted 1 F32     9.0   3.86 [3.85, 4.06]    6.34 [6.31, 6.35]
#   scan_x restricted 2 F32    17.9   5.95 [5.79, 5.98]   53.67 [51.92, 53.76]
#   scan_x polarized 0 F64     20.8   2.14 [2.13, 2.15]    5.04 [5.04, 5.05]
#   scan_x polarized 1 F64     42.5   1.55 [1.54, 1.56]    2.47 [2.46, 2.47]
#   scan_x polarized 2 F64    113.0   1.96 [1.95, 1.99]   35.07 [35.01, 35.42]
#   scan_x polarized 0 F32      8.4   5.31 [5.30, 5.41]   12.46 [12.43, 12.53]
#   scan_x polarized 1 F32     17.7   3.74 [3.74, 3.75]    5.94 [5.92, 5.94]
#   scan_x polarized 2 F32     45.1   4.89 [4.81, 4.93]   88.82 [86.41, 89.74]
#   scan_c restricted 0 F64    35.3   1.67 [1.65, 1.68]    2.42 [2.39, 2.42]
#   scan_c restricted 1 F64    51.6   1.40 [1.39, 1.41]    1.72 [1.72, 1.74]
#   scan_c restricted 2 F64    64.6   2.81 [2.78, 2.82]   21.27 [21.05, 21.39]
#   scan_c restricted 0 F32    13.4   4.42 [4.33, 4.42]    6.39 [6.28, 6.40]
#   scan_c restricted 1 F32    18.5   3.92 [3.87, 3.92]    4.80 [4.74, 4.81]
#   scan_c restricted 2 F32    27.1   6.70 [6.68, 6.76]   51.00 [50.92, 51.30]
#   scan_c polarized 0 F64     41.1   1.97 [1.97, 1.97]    4.15 [4.03, 4.17]
#   scan_c polarized 1 F64     58.7   1.71 [1.66, 1.71]    2.92 [2.92, 2.92]
#   scan_c polarized 2 F64    113.4   3.38 [3.32, 3.40]   53.18 [53.08, 53.91]
#   scan_c polarized 0 F32     14.1   5.72 [5.64, 5.79]   11.71 [11.66, 11.72]
#   scan_c polarized 1 F32     23.1   4.34 [4.16, 4.38]    7.38 [7.15, 7.40]
#   scan_c polarized 2 F32     50.7   7.50 [6.32, 7.55]  119.86 [101.37, 123.64]
#
# Five Float64 cells are below 1.75 against Libxc in this kernel already: scan_x restricted 1,
# scan_x polarized 1, scan_c restricted 0 and 1, scan_c polarized 1. Every cell is above 1.05
# against rustxc. Elementary operations per point, counted from the code (series operations):
# scan_x per channel: 1 cbrt, 2 sqrt, 3 exp (switch, b₄ and b₃ terms), 1 expm1 (g_x), 6 series
# divisions or inverses; scan_c (both spins): 1 inverse cbrt and 5 cbrt (r_s, u±, n_α, n_β, n),
# 2 sqrt, 7 log1p (three PW92 fits, two each in H₁ and H₀), 4 expm1 (w₁, 1 − g, w₀, 1 − g_∞),
# 1 exp (switch), about 10 series divisions.


using PureXC, PureTaylor, Printf

const PX = PureXC
isdefined(Main, :grid_points) || include(joinpath(@__DIR__, "..", "libxc", "grid.jl"))

# ---------------------------------------------------------------------------------------------
# The two functionals, written from `specs/mgga/mgga_x_scan.md` and `mgga_c_scan.md` with the
# switching helper below, generic in the number type (Float64, Float32, BigFloat; plain or Taylor).
# ---------------------------------------------------------------------------------------------

# The cutoff X of the switching function and of the tails, per value type.
cutoff_x(::Type{Float32}) = 85.0f0
cutoff_x(::Type{T}) where {T} = T(200)

vtype(x) = typeof(value(x))
const BIG = 512

# Constants: each rational or derived one in BigFloat, rounded once to T.
bigc(s) = parse(BigFloat, s)
function scan_x_constants(::Type{T}) where {T}
    return setprecision(BigFloat, BIG) do
        μ = big(10) / 81
        k1 = bigc("0.065")
        b2 = sqrt(big(5913) / 405000)
        b1 = (big(511) / 13500) / (2b2)
        b4 = μ^2 / k1 - big(1606) / 18225 - b1^2
        c = (;
            c1 = bigc("0.667"), c2 = bigc("0.8"), d = bigc("1.24"), k1, h0 = bigc("1.174"), a1 = bigc("4.9479"),
            μ, b1, b2, b3 = bigc("0.5"), b4,
            cx = 3 / big(4) * cbrt(3 / big(π)), cp = 4 * cbrt(3 * big(π)^2)^2, ct = 3 * cbrt(3 * big(π)^2)^2 / 10,
        )
        map(T, c)
    end
end
function scan_c_constants(::Type{T}) where {T}
    return setprecision(BigFloat, BIG) do
        c = (;
            c1 = bigc("0.64"), c2 = bigc("1.5"), d = bigc("0.7"), b1c = bigc("0.0285764"), b2c = bigc("0.0889"),
            b3c = bigc("0.125541"), β0 = bigc("0.06672455060314922"), βa = bigc("0.1"), βb = bigc("0.1778"),
            γ = (1 - log(big(2))) / big(π)^2, χ = bigc("0.12802585262625815"), G = bigc("2.363"),
            cp = 4 * cbrt(3 * big(π)^2)^2, ct6 = 3 * cbrt(6 * big(π)^2)^2 / 10,
            t2c = cbrt(3 * big(π)^2 / 16)^2, rsc = cbrt(3 / (4 * big(π))),
        )
        map(T, c)
    end
end

const KX = Dict{DataType, Any}()
const KC = Dict{DataType, Any}()
kx(::Type{T}) where {T} = get!(() -> scan_x_constants(T), KX, T)
const KX64, KX32, KC64, KC32 = scan_x_constants(Float64), scan_x_constants(Float32), scan_c_constants(Float64), scan_c_constants(Float32)
kx(::Type{Float64}) = KX64
kx(::Type{Float32}) = KX32
kc(::Type{Float64}) = KC64
kc(::Type{Float32}) = KC32
const PW = Dict{DataType, Any}()
const PW64, PW32 = PX.lda_c_pw_mod(Float64), PX.lda_c_pw_mod(Float32)
pwmod(::Type{T}) where {T} = get!(() -> PX.lda_c_pw_mod(T), PW, T)
pwmod(::Type{Float64}) = PW64
pwmod(::Type{Float32}) = PW32
kc(::Type{T}) where {T} = get!(() -> scan_c_constants(T), KC, T)

# (α < 1, q₀): the branch and the value of q, c₁α/(1 − α) or c₂/(α − 1); q₀ is Inf at α = 1.
@inline function switch_q0(a0, c1, c2)
    left = a0 < 1
    return left, ifelse(left, c1 * a0 / (1 - a0), c2 / (a0 - 1))
end

# The switch: cut = !(q₀ ≤ X) on the value (true at α = 1 and for NaN), one series division by a
# denominator replaced by 1 where cut, one exponential of −ifelse(cut, 0, q), f = ifelse(cut, 0, s·e)
# with s = 1 (α < 1) or −d (α > 1). `rec` receives the value passed to the exponential.
@inline function scan_switch(α, c1, c2, d, X; rec = nothing)
    a0 = value(α)
    left, q0 = switch_q0(a0, c1, c2)
    cut = !(q0 <= X)
    o = one(α)
    num = ifelse(left, c1 * α, c2 + zero(α))
    den = ifelse(cut, o, ifelse(left, o - α, α - o))
    q = num / den
    arg = -ifelse(cut, zero(q), q)
    isnothing(rec) || rec(value(arg))
    e = fast_exp(arg)
    s = ifelse(left, one(a0), -d)
    return ifelse(cut, zero(e), s * e)
end

# Alternative A: both branch series evaluated, then selected; `rec` receives both exponential
# arguments. Returns the selected f and the two branches.
@inline function switch_two_branch(α, c1, c2, d, X; rec = nothing)
    a0 = value(α)
    o = one(α)
    qL = c1 * α / (o - α)
    qR = c2 / (α - o)
    isnothing(rec) || (rec(-value(qL)); rec(-value(qR)))
    fL = fast_exp(-qL)
    fR = -d * fast_exp(-qR)
    left, q0 = switch_q0(a0, c1, c2)
    return ifelse(!(q0 <= X), zero(fL), ifelse(left, fL, fR)), (fL, fR)
end

# Alternative B: `scan_switch` without the value-level cut of the denominator and the argument.
# Returns the selected f and the unselected exponential.
@inline function switch_no_cut(α, c1, c2, d, X; rec = nothing)
    a0 = value(α)
    left, q0 = switch_q0(a0, c1, c2)
    o = one(α)
    num = ifelse(left, c1 * α, c2 + zero(α))
    den = ifelse(left, o - α, α - o)
    q = num / den
    isnothing(rec) || rec(-value(q))
    e = fast_exp(-q)
    s = ifelse(left, one(a0), -d)
    return ifelse(!(q0 <= X), zero(e), s * e), e
end

# g_x of rule 7 in the −expm1 form, cut where a₁p^(−1/4) > X (p replaced by 1 there); `rule =
# false` evaluates it without the cut.
@inline function scan_gx(p, a1, X; rule = true)
    o = one(p)
    z0 = a1 / fast_sqrt(fast_sqrt(value(p)))
    cut = rule & !(z0 <= X)
    pg = ifelse(cut, o, p)
    g = -fast_expm1(-(a1 * inv(fast_sqrt(fast_sqrt(pg)))))
    return ifelse(cut, o, g)
end

# F_x(p, α) of (E2)–(E5) with rules 6–9.
@inline function scan_fx(p, α, ::Type{T}; X = cutoff_x(T), rule7 = true) where {T}
    c = kx(T)
    o = one(p + α)
    # rule 8: the b₄ term b₄p²·exp(−|b₄|p/μ)
    u = abs(c.b4) * p / c.μ
    cut4 = !(value(u) <= X)
    # The cut as a factor 0 or 1 (no select): a select of a constant argument lets LLVM thread the
    # loop into two paths, which keeps it scalar.
    m4 = convert(T, !cut4)
    t4 = (((c.b4 * p) * p) * fast_exp(-(u * m4))) * m4
    # rule 9: the b₃ term b₂(1 − α)·exp(−b₃(1 − α)²)
    v = o - α
    w = (c.b3 * v) * v
    cut3 = !(value(w) <= X)
    t3 = ifelse(cut3, zero(o), (c.b2 * v) * fast_exp(-ifelse(cut3, zero(w), w)))
    b = c.b1 * p + t3
    y = (c.μ * p + t4) + b * b
    h1 = o + c.k1 * y / (c.k1 + y)
    f = scan_switch(α, c.c1, c.c2, c.d, X)
    gx = scan_gx(p + zero(o), c.a1, X; rule = rule7)
    return (h1 + f * (c.h0 - h1)) * gx
end

raise(x::Real, f) = max(x, convert(typeof(x), f))
raise(x::Taylor, f) = PX._raise(x, f)
with_value(x::Real, v) = convert(typeof(x), v)
with_value(x::Taylor, v) = PX._with_value(x, v)

# Rules 3–5 on one channel (or the restricted input): σ raised to σ_thr², τ to τ_thr, then σ
# lowered to 8nτ (value only, so the derivatives are partials at the modified inputs).
@inline function scan_inputs(n, σ, τ, ::Type{T}) where {T}
    sfl = T == Float32 ? floatmin(Float32) : T(1.0000000000000027e-20)^2
    σ = raise(σ, sfl)
    τ = raise(τ, T(1.0e-20))
    cap = 8 * value(n) * value(τ)
    σ = ifelse(value(σ) > cap, with_value(σ, cap), σ)
    return σ, τ
end

# e(n, σ, τ) of (E1) after the rules.
@inline function scan_x_raw(n, σ, τ, ::Type{T}; kw...) where {T}
    c = kx(T)
    n13 = fast_cbrt(n)
    n43 = n * n13
    p = σ / ((c.cp * n43) * n43)
    α = (τ - σ / (8n)) / (((c.ct * n) * n13) * n13)
    return (-c.cx * n43) * scan_fx(p, α, T; kw...)
end

# Restricted scan_x (rule 2: zero for n ≤ 2 n_thr; the density is raised there only to keep the
# discarded evaluation finite).
@inline function scan_x_restricted(n, σ, τ; T = vtype(n), kw...)
    cut = value(n) <= 2 * T(1.0e-15)
    nr = raise(n, 2 * T(1.0e-15))
    σ, τ = scan_inputs(nr, σ, τ, T)
    e = scan_x_raw(nr, σ, τ, T; kw...)
    return ifelse(cut, zero(e), e)
end

# One polarized channel: ½ e(2n_σ, 4σ_σσ, 2τ_σ), zero at n_σ ≤ n_thr.
@inline function scan_x_channel(n, σ, τ; T = vtype(n), kw...)
    cut = value(n) <= T(1.0e-15)
    nr = raise(n, T(1.0e-15))
    σ, τ = scan_inputs(nr, σ, τ, T)
    e = scan_x_raw(2nr, 4σ, 2τ, T; kw...) / 2
    return ifelse(cut, zero(e), e)
end

# scan_c: ε_c of (E1)–(E4) on the raised channels a, b (rules 2 and 7), σ_tot after rules 3–6 and
# 8, τ_tot = τα + τβ. Restricted: a = b = n/2.
@inline function scan_c_eps(a, b, σt, τt, ::Type{T}; X = cutoff_x(T), εζ = T == Float32 ? eps(Float32) : T(2.220446049250313e-16)) where {T}
    εζ = T(εζ)
    c = kc(T)
    pw = pwmod(T)
    n = a + b
    ζ, up, um = PX._zeta_parts(a, b)
    up0, um0 = value(up), value(um)
    rs = c.rsc * PX.fast_invcbrt(n)
    εL = PX._pw92_eps(pw, rs, ζ, up0, um0, εζ)
    p, m = PX._zeta_factors(ζ, up0, um0)
    pr, mr = raise(p, εζ), raise(m, εζ)
    cp, cm = fast_cbrt(pr), fast_cbrt(mr)
    e13 = cbrt(εζ)
    p23 = ifelse(up0 < εζ, zero(cp) + e13 * e13, cp * cp)
    m23 = ifelse(um0 < εζ, zero(cm) + e13 * e13, cm * cm)
    p43 = ifelse(up0 < εζ, zero(cp) + εζ * e13, pr * cp)
    m43 = ifelse(um0 < εζ, zero(cm) + εζ * e13, mr * cm)
    φ = (p23 + m23) / 2
    dx = (p43 + m43) / 2
    pmr = ifelse(up0 < εζ, zero(p) + εζ, p) * ifelse(um0 < εζ, zero(m) + εζ, m)
    ζ2 = ζ * ζ
    ζ4 = ζ2 * ζ2
    omz12 = (pmr * (1 + ζ2)) * ((1 + ζ4) + ζ4 * ζ4)
    ca, cb = fast_cbrt(a), fast_cbrt(b)
    tud = c.ct6 * ((a * ca) * ca + (b * cb) * cb)
    nc = fast_cbrt(n)
    n43 = n * nc
    s2 = σt / ((c.cp * n43) * n43)
    t2 = (c.t2c * s2) / ((φ * φ) * rs)
    α = (τt - σt / (8n)) / tud
    φ3 = (φ * φ) * φ
    β = (c.β0 * (1 + c.βa * rs)) / (1 + c.βb * rs)
    w1 = fast_expm1(-εL / (c.γ * φ3))
    A = β / (c.γ * w1)
    omg = -fast_expm1(-fast_log1p(4A * t2) / 4)
    ε1 = εL + (c.γ * φ3) * fast_log1p(w1 * omg)
    εL0 = -c.b1c / ((1 + c.b2c * fast_sqrt(rs)) + c.b3c * rs)
    w0 = fast_expm1(-εL0 / c.b1c)
    omgi = -fast_expm1(-fast_log1p((4 * c.χ) * s2) / 4)
    ε0 = ((εL0 + c.b1c * fast_log1p(w0 * omgi)) * (1 - c.G * (dx - 1))) * omz12
    fc = scan_switch(α, c.c1, c.c2, c.d, X)
    return ε1 + fc * (ε0 - ε1)
end

# Restricted scan_c (rule 1, strict).
@inline function scan_c_restricted(n, σ, τ; T = vtype(n), kw...)
    cut = value(n) < T(1.0e-15)
    nr = raise(n, T(1.0e-15))
    σ, τ = scan_inputs(nr, σ, τ, T)
    h = nr / 2
    e = nr * scan_c_eps(h, h, σ, τ, T; kw...)
    return ifelse(cut, zero(e), e)
end

# The 4-variable piece of polarized scan_c, at the values of `scan_c_piece_values`.
@inline scan_c_piece(a, b, σt, τt; T = vtype(a), kw...) = (a + b) * scan_c_eps(a, b, σt, τt, T; kw...)

# Polarized scan_c rules 1–6 and 8 at value level: (cut, raised n_α, raised n_β, σ_tot, τ_tot).
@inline function scan_c_piece_values(ρ, σ, τ, ::Type{T}) where {T}
    nthr = T(1.0e-15)
    cut = ρ[1] + ρ[2] < nthr
    a, b = max(ρ[1], nthr), max(ρ[2], nthr)
    sfl = T == Float32 ? floatmin(Float32) : T(1.0000000000000027e-20)^2
    ta, tb = max(τ[1], T(1.0e-20)), max(τ[2], T(1.0e-20))
    saa, sbb = max(σ[1], sfl), max(σ[3], sfl)
    caa, cbb = min(saa, 8a * ta), min(sbb, 8b * tb)
    sab = σ[2] * ifelse(caa == saa, one(T), fast_sqrt(caa / saa)) * ifelse(cbb == sbb, one(T), fast_sqrt(cbb / sbb))
    return cut, a, b, max(caa + 2sab + cbb, sfl), ta + tb
end
function scan_c_piece_inputs(ρ, σ, τ, ::Type{T}) where {T}
    cut, v... = scan_c_piece_values(ρ, σ, τ, T)
    return cut ? nothing : v
end

# ---------------------------------------------------------------------------------------------
# Evaluation helpers
# ---------------------------------------------------------------------------------------------

@generated seed_vars(::Val{K}, x::NTuple{N, Any}, s::NTuple{N, Any}) where {K, N} =
    Expr(:tuple, (:(variable(Val($N), Val($K), Val($i), x[$i], s[$i])) for i in 1:N)...)

# The derivatives of orders 0 to K of `f` at x with seed scales s, in the order of the variables.
derivs(f, ::Val{K}, x, s; kw...) where {K} = derivatives(f(seed_vars(Val(K), x, s)...; kw...), map(inv, s))

relerr(a, b) = iszero(b) ? (iszero(a) ? 0.0 : Inf) : Float64(abs((a - b) / b))

# Polarized scan_x and scan_c over the seven inputs (ρα, ρβ, σαα, σαβ, σββ, τα, τβ).
scan_x_polarized(ra, rb, saa, sab, sbb, ta, tb; T = vtype(ra), kw...) =
    scan_x_channel(ra, saa, ta; T, kw...) + scan_x_channel(rb, sbb, tb; T, kw...) + 0 * sab
function scan_c_polarized(ra, rb, saa, sab, sbb, ta, tb; T = vtype(ra), kw...)
    v = scan_c_piece_inputs(value.((ra, rb)), value.((saa, sab, sbb)), value.((ta, tb)), T)
    isnothing(v) && return zero(ra + rb + saa + sab + sbb + ta + tb)
    a, b, st, tt = v
    σt = PX._with_value(saa + 2sab + sbb, st)
    τt = PX._with_value(ta + tb, tt)
    return scan_c_piece(PX._with_value(ra, a), PX._with_value(rb, b), σt, τt; T, kw...)
end

# Libxc's order-2 layout of the seven-input derivatives `d` (multi-index order of PureTaylor).
function libxc_layout(d, ::Val{N}) where {N}
    idx = PureTaylor.multi_indices(Val(N), Val(2))
    D = Dict(α => d[j] for (j, α) in enumerate(idx))
    e(i) = ntuple(k -> k == i ? 1 : 0, Val(N))
    e(i, j) = ntuple(k -> (k == i) + (k == j), Val(N))
    N == 3 && return (;
        zk = D[e(0)], vrho = (D[e(1)],), vsigma = (D[e(2)],), vtau = (D[e(3)],),
        v2rho2 = (D[e(1, 1)],), v2rhosigma = (D[e(1, 2)],), v2rhotau = (D[e(1, 3)],),
        v2sigma2 = (D[e(2, 2)],), v2sigmatau = (D[e(2, 3)],), v2tau2 = (D[e(3, 3)],),
    )
    R, S, U = (1, 2), (3, 4, 5), (6, 7)
    pairs2(A) = [(A[i], A[j]) for i in eachindex(A) for j in i:lastindex(A)]
    cross(A, B) = [(a, b) for a in A for b in B]
    g(l) = Tuple(D[e(i, j)] for (i, j) in l)
    return (;
        zk = D[e(0)], vrho = Tuple(D[e(i)] for i in R), vsigma = Tuple(D[e(i)] for i in S),
        vtau = Tuple(D[e(i)] for i in U), v2rho2 = g(pairs2(R)), v2rhosigma = g(cross(R, S)),
        v2rhotau = g(cross(R, U)), v2sigma2 = g(pairs2(S)), v2sigmatau = g(cross(S, U)), v2tau2 = g(pairs2(U)),
    )
end

# Libxc-layout outputs of orders 0 to 2 (zk = e/n with the caller's n) of `f` at a restricted
# (n, σ, τ) or polarized ((ρα, ρβ), (σαα, σαβ, σββ), (τα, τβ)) point, in the number type T.
function oracle(f::Symbol, p, ::Type{T}; kw...) where {T}
    if p[1] isa Tuple
        x = T.((p[1]..., p[2]..., p[3]...))
        s = map(v -> max(abs(v), T(1.0e-30)), x)
        g = f === :x ? scan_x_polarized : scan_c_polarized
        o = libxc_layout(derivs((a...) -> g(a...; T, kw...), Val(2), x, s), Val(7))
        n = x[1] + x[2]
    else
        x = T.(p)
        s = map(v -> max(abs(v), T(1.0e-30)), x)
        g = f === :x ? scan_x_restricted : scan_c_restricted
        o = libxc_layout(derivs((a...) -> g(a...; T, kw...), Val(2), x, s), Val(3))
        n = x[1]
    end
    return merge(o, (; zk = o.zk / n))
end

const SWITCHES = (; x = (0.667, 0.8, 1.24), c = (0.64, 1.5, 0.7))
switch_constants(name, ::Type{T}) where {T} = name === :x ? (kx(T).c1, kx(T).c2, kx(T).d) : (kc(T).c1, kc(T).c2, kc(T).d)

# The derivatives f^(k)(α), k = 0…K, of the exact switch branch at α (BigFloat, no cut).
function switch_derivs_big(name, α, K)
    c1, c2, d = switch_constants(name, BigFloat)
    a = variable(Val(1), Val(K), Val(1), α, one(α))
    f = α < 1 ? exp(-(c1 * a / (1 - a))) : -d * exp(-(c2 / (a - 1)))
    return [f.c[k + 1] * factorial(big(k)) for k in 0:K]
end

# Step 1: the switch at q = X and its condition in α.
function step1()
    setprecision(BigFloat, BIG) do
        for name in (:x, :c), X in (200, 85)
            c1, c2, _ = switch_constants(name, BigFloat)
            for (side, α) in (("left", X / (X + c1)), ("right", 1 + c2 / X))
                f = switch_derivs_big(name, α, 10)
                m = abs.(f)
                @printf(
                    "f_%s X=%3d %-5s α=%.10f  max|f^(k)| k≤2 %.2e  k≤6 %.2e  k=7 %.2e  k=8 %.2e  k=9 %.2e  k=10 %.2e  k≤10 %.2e\n",
                    name, X, side, α, maximum(m[1:3]), maximum(m[1:7]), m[8], m[9], m[10], m[11], maximum(m)
                )
            end
        end
        println("condition κ_k = |α f^(k+1)/f^(k)| of the k-th α-derivative, k = 0…10")
        for name in (:x, :c)
            c1, c2, _ = switch_constants(name, BigFloat)
            pts = [
                ("edge L 200", 200 / (200 + c1)), ("edge R 200", 1 + c2 / 200), ("edge L 85", 85 / (85 + c1)),
                ("edge R 85", 1 + c2 / 85), [(string(a), big(a)) for a in (0.9, 0.97, 0.99, 1.005, 1.01, 1.02)]...,
            ]
            for (label, α) in pts
                f = switch_derivs_big(name, BigFloat(α), 11)
                κ = [Float64(abs(α * f[k + 2] / f[k + 1])) for k in 0:10]
                @printf("f_%s %-11s κ: %s\n", name, label, join((@sprintf("%.1e", v) for v in κ), " "))
            end
        end
    end
    return nothing
end

exp_domain(::Type{Float32}) = 85.0f0
exp_domain(::Type{Float64}) = 700.0

# The α values of Step 2 for cutoff X: the Review Focus points and, for each band edge E and each
# side, 50 values E·(1 ± δ), δ log-spaced from 1e-1 to 1e-15 (1e-1 to 1e-7 in Float32).
function step2_alphas(name, ::Type{T}) where {T}
    c1, c2, _ = switch_constants(name, Float64)
    X = Float64(cutoff_x(T))
    E = (X / (X + c1), 1 + c2 / X)
    pts = Float64[1, 1 - 1.0e-12, 1 + 1.0e-12]
    for e in E, σ in (-1, 1)
        push!(pts, e * (1 + σ * 1.0e-9))
        for δ in exp10.(range(-1, T == Float32 ? -7 : -15; length = 50))
            push!(pts, e * (1 + σ * δ))
        end
    end
    return unique(T.(pts))
end

# The BigFloat reference series of the switch at α₀ + h·t (with the cut decided in T, `cut`), and
# its componentwise condition in the coefficients q_j of q: Σ_j |q_j ∂c_k/∂q_j|/|c_k|.
function switch_ref(name, a0, h, ::Val{K}, cut) where {K}
    c1, c2, d = switch_constants(name, BigFloat)
    a = variable(Val(1), Val(K), Val(1), BigFloat(a0), BigFloat(h))
    cut && return (zero(a).c, zero(a).c)
    q = a0 < 1 ? c1 * a / (1 - a) : c2 / (a - 1)
    s = a0 < 1 ? one(BigFloat) : -d
    λ = big"1e-60"
    f0 = (s * exp(-q)).c
    κ = map(_ -> zero(BigFloat), f0)
    for j in eachindex(q.c)
        qj = typeof(q)(ntuple(i -> i == j ? q.c[i] * (1 + λ) : q.c[i], length(q.c)))
        f1 = (s * exp(-qj)).c
        κ = map((k, x, y) -> iszero(x) ? k : k + abs((y - x) / (λ * x)), κ, f0, f1)
    end
    return f0, κ
end

# Step 2: `scan_switch` and the two alternatives in T at orders 0…K.
function step2(::Type{T}, ::Val{K}) where {T, K}
    setprecision(BigFloat, BIG) do
        dom = exp_domain(T)
        for name in (:x, :c)
            c1, c2, d = switch_constants(name, T)
            X = cutoff_x(T)
            αs = step2_alphas(name, T)
            amin, amax = T(Inf), T(-Inf)
            nonfinite = 0
            maxr, maxe, worst, worste = 0.0, 0.0, nothing, nothing
            zeros_ok, ncut = true, 0
            altA = (nonfinite_unselected = 0, outside = 0, nonfinite_selected = 0)
            altB = (nonfinite_unselected = 0, outside = 0, nonfinite_selected = 0)
            for s in (0.0, 1.0, 10.0), α0 in αs
                h = T(max(Float64(α0) + 5 / 3 * s^2, 1.0))
                a = variable(Val(1), Val(K), Val(1), α0, h)
                f = scan_switch(a, c1, c2, d, X; rec = v -> (amin = min(amin, v); amax = max(amax, v)))
                cut = !(switch_q0(α0, c1, c2)[2] <= X)
                all(isfinite, f.c) || (nonfinite += 1)
                if cut
                    ncut += 1
                    zeros_ok &= all(iszero, f.c)
                end
                ref, κ = switch_ref(name, α0, h, Val(K), cut)
                for k in 0:K
                    iszero(ref[k + 1]) && (f.c[k + 1] == 0 || (zeros_ok = false); continue)
                    e = relerr(BigFloat(f.c[k + 1]), ref[k + 1])
                    r = e / (eps(T) * (1 + Float64(κ[k + 1])))
                    e / eps(T) > maxe && (maxe = e / eps(T); worste = (α0, s, k, Float64(κ[k + 1])))
                    r > maxr && (maxr = r; worst = (α0, s, k, e / eps(T), Float64(κ[k + 1])))
                end
                argsA = T[]
                fA, (fL, fR) = switch_two_branch(a, c1, c2, d, X; rec = v -> push!(argsA, v))
                left = α0 < 1
                un = left ? fR : fL
                altA = (
                    nonfinite_unselected = altA.nonfinite_unselected + !all(isfinite, un.c),
                    outside = altA.outside + any(v -> !(abs(v) <= dom), argsA),
                    nonfinite_selected = altA.nonfinite_selected + !all(isfinite, fA.c),
                )
                argsB = T[]
                fB, eB = switch_no_cut(a, c1, c2, d, X; rec = v -> push!(argsB, v))
                altB = (
                    nonfinite_unselected = altB.nonfinite_unselected + !all(isfinite, eB.c),
                    outside = altB.outside + any(v -> !(abs(v) <= dom), argsB),
                    nonfinite_selected = altB.nonfinite_selected + !all(isfinite, fB.c),
                )
            end
            n = 3 * length(αs)
            @printf(
                "%s f_%s orders 0–%d, %d evaluations (%d cut): exp argument in [%.4g, %.4g] (domain ±%g); non-finite %d; cut entries all == 0: %s\n",
                T, name, K, n, ncut, amin, amax, dom, nonfinite, zeros_ok
            )
            @printf(
                "    max err/eps %.3g (α=%s s=%g order %d, κ_q %.3g); max err/(eps·(1+κ_q)) %.3g at α=%s s=%g order %d (err/eps %.3g, κ_q %.3g)\n",
                maxe, worste..., maxr, worst...
            )
            println("    two-branch: ", altA, "\n    no value cut: ", altB)
        end
    end
    return nothing
end

# The driver's seed scales: a density at itself (at least n_thr), a σ at max(|σ|, 4(3π²)^(2/3)n^(8/3))
# with n the total density, τ at max(|τ_tot|, τ_unif(n)) (polarized: τα and τβ share it).
function driver_seeds(x::NTuple{3, T}) where {T}
    m = floatmin(T)
    return (max(x[1], T(1.0e-15), m), max(abs(x[2]), PX._sigma_size(x[1]), m), max(x[3], PX._tau_size(x[1]), m))
end
function driver_seeds(x::NTuple{7, T}) where {T}
    m = floatmin(T)
    n = x[1] + x[2]
    t = max(x[6] + x[7], PX._tau_size(n), m)
    sg(v) = max(abs(v), PX._sigma_size(n), m)
    return (max(x[1], T(1.0e-15), m), max(x[2], T(1.0e-15), m), sg(x[3]), sg(x[4]), sg(x[5]), t, t)
end

# The scaled series coefficients (seeded as the driver seeds) of functional `f` at point p in T.
function scaled_series(f::Symbol, p, ::Type{T}, ::Val{K}; kw...) where {T, K}
    pol = p[1] isa Tuple
    x = pol ? T.((p[1]..., p[2]..., p[3]...)) : T.(p)
    g = pol ? (f === :x ? scan_x_polarized : scan_c_polarized) : (f === :x ? scan_x_restricted : scan_c_restricted)
    return g(seed_vars(Val(K), x, driver_seeds(x))...; T, kw...).c
end

# Step 3a: g_x at the σ floor with n = 1e3, restricted, without and with rule 7.
function step3_gx()
    for rule7 in (false, true), α in (0.5, 1.0)
        n = 1.0e3
        τ = Float64(kx(Float64).ct) * n^(5 / 3) * α
        c = scaled_series(:x, (n, 0.0, τ), Float64, Val(10); rule7)
        bad = count(!isfinite, c)
        @printf(
            "g_x rule 7 %-5s n=1e3 σ=0 (floor) α=%.1f order 10: %d of %d scaled coefficients non-finite (NaN %d)\n",
            rule7, α, bad, length(c), count(isnan, c)
        )
    end
    # p^(−1/4) alone at the floor, p seeded at scale 1 (σ at 4(3π²)^(2/3)n^(8/3))
    p0 = 1.0000000000000052e-40 / Float64(kx(Float64).cp * 1.0e3^(8 / 3))
    pv = variable(Val(1), Val(10), Val(1), p0, 1.0)
    z = kx(Float64).a1 * inv(sqrt(sqrt(pv)))
    @printf(
        "  p = %.3g: a₁p^(−1/4) series: first non-finite order %s; exp(−a₁p^(−1/4)) value %.3g\n",
        p0, something(findfirst(!isfinite, z.c), 0) - 1, exp(-value(z))
    )
    return nothing
end

# Step 3b: the b₄ and b₃ terms across their cutoffs, each as a series in its own variable seeded
# at its value, with and without the value-level cut.
function step3_terms(::Type{T}, ::Val{K}) where {T, K}
    c = kx(T)
    X = cutoff_x(T)
    dom = exp_domain(T)
    for (label, u0s) in (("b4", (X * (1 - 1.0f-6), X * (1 + 1.0f-6), 2X, T(745.2))), ("b3", (X * (1 - 1.0f-6), X * (1 + 1.0f-6), 2X, T(745.2))))
        for u0 in u0s
            if label == "b4"
                p0 = T(u0 * c.μ / abs(c.b4))
                pv = variable(Val(1), Val(K), Val(1), p0, p0)
                u = abs(c.b4) * pv / c.μ
                raw = c.b4 * pv * pv * fast_exp(-u)
                ref = c.μ * pv
            else
                v0 = T(sqrt(u0 / c.b3))
                α0 = 1 + v0
                av = variable(Val(1), Val(K), Val(1), α0, α0)
                v = 1 - av
                u = c.b3 * v * v
                raw = (c.b2 * v) * fast_exp(-u)
                ref = one(av)
            end
            cut = !(value(u) <= X)
            @printf(
                "%s %s u=%-9.4g cut=%-5s exp arg %s domain; uncut series finite %-5s max|term/ref coef| %.2e\n",
                T, label, u0, cut, abs(value(u)) <= dom ? "inside" : "OUTSIDE", all(isfinite, raw.c),
                maximum(abs.(raw.c) ./ max.(abs.(ref.c), abs(value(ref))))
            )
        end
    end
    return nothing
end

# Step 3c: α at τ up to floatmax(T): the largest α (powers of 10) at which every scaled coefficient
# of scan_x and scan_c (restricted, orders K) is finite, and the largest |scaled coefficient of α|.
function step3_alpha(::Type{T}, ::Val{K}) where {T, K}
    c = kx(T)
    for f in (:x, :c), n in T.((3.0e-15, 1.0e-10, 1.0, 1.0e3)), s in T.((0, 1))
        σ = s^2 * c.cp * n^(T(8) / 3)
        last_ok, first_bad = T(0), T(0)
        for j in 0:(T == Float32 ? 39 : 309)
            α = T(exp10(j))
            τ = σ / (8n) + α * c.ct * n^(T(5) / 3)
            isfinite(τ) || break
            co = scaled_series(f, (n, σ, τ), T, Val(K))
            if all(isfinite, co)
                last_ok = α
            else
                first_bad = α
                break
            end
        end
        x = (n, σ, last_ok * c.ct * n^(T(5) / 3))
        v = seed_vars(Val(K), x, driver_seeds(x))
        αs = (v[3] - v[2] / (8v[1])) / (c.ct * v[1] * cbrt(v[1])^2)
        @printf(
            "%s scan_%s order %d n=%.0e s=%g: finite up to α=%.0e, first non-finite %.0e (τ finite up to α≈%.1e); max|scaled α coef| at the last %.2e\n",
            T, f, K, n, s, last_ok, first_bad, floatmax(T) / (c.ct * n^(T(5) / 3)), maximum(abs, αs.c)
        )
    end
    return nothing
end

# Step 3d: Float32 orders 0–2 over the meta-GGA oracle grid (`test/libxc/grid.jl`), at every point
# that rounded to Float32 is above the Float32 thresholds (σ floor floatmin(Float32), τ_thr 1f-20,
# n_thr 1f-15), seeded as the driver seeds. A point with a non-finite output is evaluated in
# BigFloat (cutoffs X = 85, ε_ζ = eps(Float32), inputs raised to the Float32 floors first): it counts
# as an intermediate overflow when every exact output is finite and at most floatmax(Float32).
function step3_f32()

    thr = (; thresholds = PX.default_thresholds(Float32, 1.0f-15, 1.0f-20, eps(Float32)), tau = 1.0f-20)
    fl(p) = p[1] isa Tuple ? (p[1], (max(p[2][1], floatmin(Float32)), p[2][2], max(p[2][3], floatmin(Float32))), max.(p[3], 1.0f-20)) :
        (p[1], max(p[2], floatmin(Float32)), max(p[3], 1.0f-20))
    setprecision(BigFloat, 256) do
        for f in (:x, :c), spin in (:restricted, :polarized)
            to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)
            pts = [to32(p) for p in grid_points(:mgga, spin)]
            pts = filter(p -> is_above(p, thr), pts)
            nonfin, inter, above = 0, 0, 0
            worst = nothing
            for p in pts
                pol = spin === :polarized
                x = pol ? (p[1]..., p[2]..., p[3]...) : p
                g = pol ? (f === :x ? scan_x_polarized : scan_c_polarized) : (f === :x ? scan_x_restricted : scan_c_restricted)
                s = driver_seeds(x)
                e = g(seed_vars(Val(2), x, s)...; T = Float32)
                d = derivatives(e, map(inv, s))
                all(isfinite, d) && all(isfinite, e.c) && continue
                nonfin += 1
                q = fl(p)
                xb = BigFloat.(pol ? (q[1]..., q[2]..., q[3]...) : q)
                kw = f === :x ? (; X = big(85)) : (; X = big(85), εζ = eps(Float32))
                db = derivs((a...) -> g(a...; T = BigFloat, kw...), Val(2), xb, BigFloat.(s))
                if all(v -> isfinite(v) && abs(v) <= floatmax(Float32), db)
                    inter += 1
                    worst = p
                else
                    above += 1
                end
            end
            @printf(
                "Float32 scan_%s %-10s %6d points above: %d with a non-finite output or coefficient; %d of them with an exact output above floatmax(Float32); intermediate overflows %d%s\n",
                f, spin, length(pts), nonfin, above, inter, isnothing(worst) ? "" : " (e.g. $worst)"
            )
        end
    end
    return nothing
end

# Step 4: one scan_x channel e_σ(n_σ, σ_σσ, τ_σ) at order 10, the density and σ_σσ seeded as the
# GGA exchanges seed a channel (`_exchange_seed_scales`: σ at 4(6π²)^(2/3)·n_σ^(8/3)), with the τ splits
# (1e-20, 2), (2, 1e-20) and (τ_thr, 1e6·τ_unif(n_β)), seeded with the layer's shared τ scale
# max(τα + τβ, τ_unif(n), floatmin) (and, for comparison, a per-channel τ scale
# max(τ_σ, τ_unif,σ(n_σ), floatmin)), against the same series in BigFloat.
function step4()
    dens = (1.0000001e-15, 1.0e-10, 1.0e-5, 1.0e-2, 1.0, 1.0e3)
    setprecision(BigFloat, 256) do
        for seed in (:shared, :channel)
            maxc, maxe, worst, nonfin = 0.0, 0.0, nothing, 0
            for na in dens, nb in dens, split in (:a, :b, :c), s in (0.0, 0.3)
                n = na + nb
                τ = split === :a ? (1.0e-20, 2.0) : split === :b ? (2.0, 1.0e-20) : (1.0e-20, 1.0e6 * PX._tau_size(nb))
                t = max(τ[1] + τ[2], PX._tau_size(n), floatmin(Float64))
                for (nσ, τσ) in ((na, τ[1]), (nb, τ[2]))
                    σσ = s^2 * 4 * cbrt(6π^2)^2 * nσ^(8 / 3)
                    ts = seed === :shared ? t : max(τσ, PX._tau_size(2nσ) / 2, floatmin(Float64))
                    x = (nσ, σσ, τσ)
                    sc = (max(nσ, 1.0e-15), max(σσ, PX._sigma_size(2 * max(nσ, 1.0e-15)) / 4), ts)
                    c64 = scan_x_channel(seed_vars(Val(10), x, sc)...; T = Float64).c
                    cb = scan_x_channel(seed_vars(Val(10), BigFloat.(x), BigFloat.(sc))...; T = BigFloat).c
                    all(isfinite, c64) || (nonfin += 1; println("    non-finite: ", (na, nb, split, s, nσ == na ? :α : :β), " first at multi-index ", PureTaylor.multi_indices(Val(3), Val(10))[findfirst(!isfinite, c64)]); continue)
                    m = maximum(abs, cb)
                    maxc = max(maxc, Float64(m))
                    iszero(m) && continue
                    for j in eachindex(cb)
                        abs(cb[j]) < 1.0e-12 * m && continue
                        e = relerr(BigFloat(c64[j]), cb[j])
                        e > maxe && (maxe = e; worst = (na, nb, split, s, nσ == na ? :α : :β, j))
                    end
                end
            end
            @printf(
                "τ seed %-7s: non-finite channel series %d; largest |scaled coefficient| %.3e; largest relative error of an entry ≥ 1e-12·max %.3e at %s\n",
                seed, nonfin, maxc, maxe, worst
            )
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Step 5: the references, through `bench/libxc_speed.jl` (Libxc.jl, and Libxc's public C functions
# of `bench/xclib.jl` for PUREXC_LIBXC_LIB and PUREXC_RUSTXC_LIB).
# ---------------------------------------------------------------------------------------------

module Bench
    const PX = Main.PureXC
    include(joinpath(dirname(dirname(@__DIR__)), "bench", "libxc_speed.jl"))
end

const SPEC_ROWS = [
    (1.0e-6, 1.0e-14, 1.0e-8), (0.01, 0.001, 0.02), (0.1, 0.01, 0.0125), (1.0, 0.5, 2.0), (100.0, 1.0e4, 1000.0),
    ((0.3, 0.1), (0.02, 0.005, 0.01), (0.15, 0.03)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (5.0, 1.0e-3)),
]

columns(a) = ndims(a) == 1 ? reshape(a, 1, :) : a
sub(o, j) = NamedTuple{keys(o)}(Tuple(o[k][:, j:j] for k in keys(o)))

# Libxc-layout outputs of orders 0 to 2 at the points `pop` (one spin case) from `L` (nothing:
# Libxc.jl), as a NamedTuple of matrices (components × points), Laplacian fields dropped.
function lib_outputs(L, id, pop)
    LX = Base.require(Main, :Libxc)
    spin = pop[1][1] isa Tuple ? :polarized : :restricted
    x = Bench.arrays(pop, eachindex(pop), Float64, spin)
    o = Bench.libxc_outputs(spin, :mgga, 2, length(pop); lapl = !isnothing(L))
    Base.invokelatest(Bench.reference_run(LX, L, id, spin === :restricted ? 1 : 2, 2, x, o))
    ks = filter(k -> !occursin("lapl", string(k)), collect(keys(o)))
    return NamedTuple{Tuple(ks)}(Tuple(columns(o[k]) for k in ks))
end

# The largest relative difference of `b` from `a` per field at point j, relative to the largest
# |entry| of the field at the point.
fielddiff(a, b, j) = Dict(f => (m = maximum(abs, view(a[f], :, j)); iszero(m) ? 0.0 : maximum(abs.(view(a[f], :, j) .- view(b[f], :, j))) / m) for f in keys(a))

function step5(; grid = true)
    libxc_lib, rustxc_lib = get(ENV, "PUREXC_LIBXC_LIB", ""), get(ENV, "PUREXC_RUSTXC_LIB", "")
    (isempty(libxc_lib) || isempty(rustxc_lib)) && error("set PUREXC_LIBXC_LIB and PUREXC_RUSTXC_LIB")
    LL, RL = Bench.XCLib(libxc_lib), Bench.XCLib(rustxc_lib)
    println("Libxc (C) ", Bench.xclib_version(LL), "; rustxc ", Bench.xclib_version(RL))
    LX = Base.require(Main, :Libxc)
    for id in (:mgga_x_scan, :mgga_c_scan), nspin in (1, 2)
        jl = try
            f = Base.invokelatest(LX.Functional, id; n_spin = nspin)
            "available, derivatives $(f.derivatives)"
        catch err
            "not available ($(sprint(showerror, err)))"
        end
        println(
            id, " nspin=", nspin, ": Libxc C ", [Bench.xclib_probe(LL, id, nspin, k) for k in 0:2],
            ", rustxc ", [Bench.xclib_probe(RL, id, nspin, k) for k in 0:2], ", Libxc.jl ", jl
        )
    end
    # §9 rows: rustxc against Libxc (C) and both against the BigFloat oracle of this file.
    for (f, id) in ((:x, :mgga_x_scan), (:c, :mgga_c_scan)), spin in (:restricted, :polarized)
        rows = filter(p -> (p[1] isa Tuple) == (spin === :polarized), SPEC_ROWS)
        lx, rx = lib_outputs(LL, id, rows), lib_outputs(RL, id, rows)
        for (j, p) in pairs(rows)
            b = setprecision(() -> oracle(f, p, BigFloat), BigFloat, BIG)
            bo = NamedTuple{keys(lx)}(Tuple(reshape(Float64.(collect(b[k] isa Tuple ? b[k] : (b[k],))), :, 1) for k in keys(lx)))
            d = fielddiff(lx, rx, j)
            dl = fielddiff(bo, sub(lx, j), 1)
            dr = fielddiff(bo, sub(rx, j), 1)
            worst(dd) = (k = argmax(dd); (k, dd[k]))
            @printf(
                "§9 %s %-10s row %d: rustxc vs Libxc worst %s %.2e; Libxc vs BigFloat %s %.2e; rustxc vs BigFloat %s %.2e\n",
                id, spin, j, worst(d)..., worst(dl)..., worst(dr)...
            )
        end
    end
    grid || return nothing
    # The oracle grid: points with an entry differing by more than 1e-6 of its field maximum.
    thr = (; thresholds = PX.default_thresholds(Float64, 1.0e-15, 1.0000000000000027e-20, eps(Float64)), tau = 1.0e-20)
    for (f, id) in ((:x, :mgga_x_scan), (:c, :mgga_c_scan)), spin in (:restricted, :polarized)
        pop = filter(p -> is_above(p, thr), grid_points(:mgga, spin))
        lx, rx = lib_outputs(LL, id, pop), lib_outputs(RL, id, pop)
        counts = Dict{Symbol, Int}()
        worstp = Dict{Symbol, Tuple{Float64, Int}}()
        for j in eachindex(pop), (k, v) in fielddiff(lx, rx, j)
            v > 1.0e-6 || continue
            counts[k] = get(counts, k, 0) + 1
            (!haskey(worstp, k) || v > worstp[k][1]) && (worstp[k] = (v, j))
        end
        println(
            id, " ", spin, ": ", length(pop), " points above; points with a disagreeing entry per field: ",
            join(("$k $(get(counts, k, 0))" for k in keys(lx)), ", ")
        )
        for (k, (v, j)) in sort(collect(worstp); by = x -> -x[2][1])[1:min(end, 3)]
            p = pop[j]
            b = setprecision(() -> oracle(f, p, BigFloat), BigFloat, 256)
            bo = NamedTuple{keys(lx)}(Tuple(reshape(Float64.(collect(b[q] isa Tuple ? b[q] : (b[q],))), :, 1) for q in keys(lx)))
            @printf(
                "  worst %s %.2e at %s: vs BigFloat Libxc %.2e, rustxc %.2e\n", k, v, p,
                fielddiff(bo, sub(lx, j), 1)[k], fielddiff(bo, sub(rx, j), 1)[k]
            )
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Step 6: plain kernels for the profile. Dense loops over points with no input validation, in the
# forms: scan_x per channel in (n_σ, σ_σσ, τ_σ), merged into the seven-input layout;
# scan_c restricted in (n, σ, τ) and polarized as the piece in (n_α, n_β, σ_tot, τ_tot), merged
# by exact replication. Outputs are one matrix per Libxc field.
# ---------------------------------------------------------------------------------------------


# Restricted seeds: density at itself, σ at 4(3π²)^(2/3)n^(8/3), τ at max(τ, τ_unif(n)).
@inline function rseeds(n::T, σ::T, τ::T) where {T}
    m = floatmin(T)
    nr = max(n, T(1.0e-15))
    return (max(n, nr, m), max(σ, PX._sigma_size(nr), m), max(τ, PX._tau_size(nr), m))
end
# Channel seeds (exchange): σ_σσ at 4(6π²)^(2/3)n_σ^(8/3), τ_σ at max(τ_σ, τ_unif,σ).
@inline function cseeds(n::T, σ::T, τ::T) where {T}
    m = floatmin(T)
    nr = max(n, T(1.0e-15))
    return (max(n, nr, m), max(σ, PX._sigma_size(2nr) / 4, m), max(τ, PX._tau_size(2nr) / 2, m))
end

@inline rx(::Val{K}, n, σ, τ) where {K} = (s = rseeds(n, σ, τ); derivatives(scan_x_restricted(seed_vars(Val(K), (n, σ, τ), s)...), map(inv, s)))
@inline rc(::Val{K}, n, σ, τ) where {K} = (s = rseeds(n, σ, τ); derivatives(scan_c_restricted(seed_vars(Val(K), (n, σ, τ), s)...), map(inv, s)))
@inline chx(::Val{K}, n, σ, τ) where {K} = (s = cseeds(n, σ, τ); derivatives(scan_x_channel(seed_vars(Val(K), (n, σ, τ), s)...), map(inv, s)))

# The 7-input layout from two channel derivative tuples (variables 1, 3, 6 and 2, 5, 7).
@generated function merge_x(::Val{K}, a::NTuple{L, T}, b::NTuple{L, T}) where {K, L, T}
    i3 = PureTaylor.multi_indices(Val(3), Val(K))
    pos = Dict(α => j for (j, α) in enumerate(i3))
    terms = map(PureTaylor.multi_indices(Val(7), Val(K))) do α
        if iszero(sum(α))
            :(a[1] + b[1])
        elseif all(iszero, (α[2], α[4], α[5], α[7]))
            :(a[$(pos[(α[1], α[3], α[6])])])
        elseif all(iszero, (α[1], α[3], α[4], α[6]))
            :(b[$(pos[(α[2], α[5], α[7])])])
        else
            :(zero(T))
        end
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

# The 7-input layout of the 4-variable piece (n_α, n_β, σ_tot, τ_tot): ∂σαβ contributes 2.
@generated function merge_c(::Val{K}, d::NTuple{L, T}) where {K, L, T}
    i4 = PureTaylor.multi_indices(Val(4), Val(K))
    pos = Dict(α => j for (j, α) in enumerate(i4))
    terms = map(PureTaylor.multi_indices(Val(7), Val(K))) do α
        j = pos[(α[1], α[2], α[3] + α[4] + α[5], α[6] + α[7])]
        iszero(α[4]) ? :(d[$j]) : :($(T(2)^α[4]) * d[$j])
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, terms...))
end

@inline px(::Val{K}, ra, rb, saa, sab, sbb, ta, tb) where {K} = merge_x(Val(K), chx(Val(K), ra, saa, ta), chx(Val(K), rb, sbb, tb))

@inline function pc(::Val{K}, ra, rb, saa, sab, sbb, ta, tb) where {K}
    T = typeof(ra)
    cut, a, b, st, tt = scan_c_piece_values((ra, rb), (saa, sab, sbb), (ta, tb), T)
    m = floatmin(T)
    n = a + b
    s = (a, b, max(st, PX._sigma_size(n), m), max(tt, PX._tau_size(n), m))
    e = scan_c_piece(seed_vars(Val(K), (a, b, st, tt), s)...)
    d = derivatives(e, map(inv, s))
    return merge_c(Val(K), map(v -> ifelse(cut, zero(v), v), d))
end

# The derivative tuple `d` (multi-index order of N variables, orders 0 to K) as the tuple of output
# fields in Libxc's layout: restricted (N = 3) each entry its own field; polarized (N = 7, groups
# ρ = 1:2, σ = 3:5, τ = 6:7) the field of each split over (ρ, σ, τ), in Libxc's component order.
@generated function fields(::Val{N}, ::Val{K}, d::NTuple{L, T}) where {N, K, L, T}
    idx = PureTaylor.multi_indices(Val(N), Val(K))
    pos = Dict(α => j for (j, α) in enumerate(idx))
    groups = N == 3 ? ((1,), (2,), (3,)) : ((1, 2), (3, 4, 5), (6, 7))
    e(vs...) = ntuple(k -> count(==(k), vs), Val(N))
    fs = Expr[]
    push!(fs, :((d[1],)))
    K >= 1 && for g in groups
        push!(fs, Expr(:tuple, (:(d[$(pos[e(i)])]) for i in g)...))
    end
    if K >= 2
        for a in 1:3, b in a:3
            ga, gb = groups[a], groups[b]
            prs = a == b ? [(ga[i], ga[j]) for i in eachindex(ga) for j in i:length(ga)] : [(x, y) for x in ga for y in gb]
            push!(fs, Expr(:tuple, (:(d[$(pos[e(x, y)])]) for (x, y) in prs)...))
        end
    end
    return Expr(:block, Expr(:meta, :inline), Expr(:tuple, fs...))
end

@inline store_fields!(::Tuple{}, ::Tuple{}, j) = nothing
@inline function store_fields!(ps::Tuple, f::Tuple, j)
    fk = first(f)
    p = first(ps)
    for i in 1:length(fk)
        unsafe_store!(p, @inbounds(fk[i]), length(fk) * (j - 1) + i)
    end
    return store_fields!(Base.tail(ps), Base.tail(f), j)
end

# Output matrices of one cell, one per field.
function cell_outputs(::Type{T}, spin, K, npoints) where {T}
    N = spin === :restricted ? 3 : 7
    rows = map(length, fields(Val(N), Val(K), ntuple(_ -> zero(T), binomial(N + K, K))))
    return Tuple(Matrix{T}(undef, r, npoints) for r in rows)
end

# Dense loops through raw pointers under `@simd ivdep`, as PureXC's `_point_loop_dense!` (no checks
# inside; the arrays are freshly allocated, disjoint and sized for the points).
@noinline function loop_r!(out::Tuple, g::F, ::Val{K}, n::Vector{T}, σ::Vector{T}, τ::Vector{T}) where {T, F, K}
    ps, pn, pσ, pτ = map(pointer, out), pointer(n), pointer(σ), pointer(τ)
    GC.@preserve out n σ τ begin
        @simd ivdep for j in 1:length(n)
            d = g(Val(K), unsafe_load(pn, j), unsafe_load(pσ, j), unsafe_load(pτ, j))
            store_fields!(ps, fields(Val(3), Val(K), d), j)
        end
    end
    return out
end

# Round-robin stores (component t of every field before component t + 1 of any), as PureXC's
# `_store_round_robin_dense!`: field-by-field stores of the exchange merge's runs of constant zeros
# become a memset that keeps the loop scalar.
@generated function store_rr!(ps::Tuple, f::Tuple, j)
    stores = Expr[]
    V = f.parameters
    for t in 1:maximum(fieldcount, V), i in eachindex(V)
        c = fieldcount(V[i])
        t <= c && push!(stores, :(unsafe_store!(ps[$i], f[$i][$t], $c * (j - 1) + $t)))
    end
    return Expr(:block, Expr(:meta, :inline), stores..., :(return nothing))
end

@noinline function loop_p!(out::Tuple, g::F, ::Val{K}, ρ::Matrix{T}, σ::Matrix{T}, τ::Matrix{T}) where {T, F, K}
    ps, pρ, pσ, pτ = map(pointer, out), pointer(ρ), pointer(σ), pointer(τ)
    GC.@preserve out ρ σ τ begin
        @simd ivdep for j in 1:size(ρ, 2)
            d = g(
                Val(K), unsafe_load(pρ, 2j - 1), unsafe_load(pρ, 2j), unsafe_load(pσ, 3j - 2), unsafe_load(pσ, 3j - 1),
                unsafe_load(pσ, 3j), unsafe_load(pτ, 2j - 1), unsafe_load(pτ, 2j),
            )
            store_rr!(ps, fields(Val(7), Val(K), d), j)
        end
    end
    return out
end

kernel(f, spin) = spin === :restricted ? (f === :x ? rx : rc) : (f === :x ? px : pc)
function run_cell!(out, f, spin, ::Val{K}, x) where {K}
    g = kernel(f, spin)
    return spin === :restricted ? loop_r!(out, g, Val(K), x...) : loop_p!(out, g, Val(K), x...)
end

# Step 6, code shape: for each cell, whether the optimized point loop has a vector body, the vector
# types inside it, and the calls it makes to Julia functions (LLVM intrinsics excluded). Run at the
# default --check-bounds.
function step6_ir()
    InteractiveUtils = Base.require(Base.PkgId(Base.UUID("b77e0a4c-d291-57a0-90e8-8db25a27a240"), "InteractiveUtils"))
    for T in (Float64, Float32), f in (:x, :c), spin in (:restricted, :polarized), K in 0:2
        g = kernel(f, spin)
        O = typeof(cell_outputs(T, spin, K, 1))
        X = spin === :restricted ? Vector{T} : Matrix{T}
        ir = sprint(io -> InteractiveUtils.code_llvm(io, spin === :restricted ? loop_r! : loop_p!, (O, typeof(g), Val{K}, X, X, X); debuginfo = :none))
        i = findfirst("vector.body:", ir)
        body = isnothing(i) ? "" : ir[first(i):end]
        j = findfirst("\n\n", body)
        body = isnothing(j) ? body : body[1:first(j)]
        widths = join(sort(unique(m.match for m in eachmatch(r"<\d+ x (double|float)>", body))), ",")
        calls = filter(c -> !startswith(c, "llvm."), unique(m.captures[1] for m in eachmatch(r"call [^@\n]*@(\"[^\"]+\"|[\w\.\$]+)", ir)))
        @printf("%s scan_%s %-10s order %d: vector body %-5s widths %-40s calls %s\n", T, f, spin, K, !isnothing(i), widths, isempty(calls) ? "none" : join(calls, " "))
    end
    return nothing
end
