# M06-L before code: the reference libraries and plain kernels of `m06l_x` (Libxc 203) and
# `m06l_c` (Libxc 233), from `docs/superpowers/specs/2026-12-05-purexc-m06.md`. Not run by the test
# suite. In a session in the bench environment, with PUREXC_LIBXC_LIB (Libxc 7.0.0 built as the
# bench's) and PUREXC_RUSTXC_LIB set:
#
#     include("PureXC/test/scans/m06_profile.jl")
#     references()     # step 2
#     check_kernels()  # the kernels against Libxc at the section-9 rows and on the grid
#
# and in a session in the test environment (StrictMode's checks enabled, so that the policy of
# `M06Kernels` acts):
#
#     include("PureXC/test/scans/m06_profile.jl")
#     kernel_ir()      # at the default --check-bounds
#     kernel_ops()     # elementary operations per point
#     proof()          # StrictModeTest's test_signatures on every timed signature
#
# and the timing from a shell, one child process per arm and round in the bench environment:
#
#     julia --project=PureXC/bench PureXC/test/scans/m06_profile.jl [rounds] [points] [out.json]
#
# References (step 2). Libxc 7.0.0 (the bench's build, C functions; Libxc.jl agrees with it bit
# for bit at every row) and rustxc 7.1.2: ids 203, 233, 450 and 236 are "available" at orders 0,
# 1 and 2 with one and with two spins in both libraries and in Libxc.jl (derivatives [0, 1, 2]).
# `xc_funcs.h` has no M06-L or M06-2X exchange-correlation id (M06 entries: 203, 233–236 and 444,
# 449, 450, plus revM06-L, revM06 and M06-SX), so a composite's reference is its components.
# rustxc against Libxc at the section-9 rows of the four specs (every field of orders 0–2, the
# largest difference relative to the field's largest entry at the point; the specs' BigFloat
# agrees with Libxc at every row, ≤ 2.2e-12):
#   rows within 1e-6: restricted n = 0.01, 1, 100 and polarized row 1 of all four ids (≤ 3.3e-9)
#   restricted n = 1e-6 (all four ids): rustxc v2sigma2 0.0 against Libxc 3.0e19 (203), −1.0e20
#     (233), 1.2e19 (450), −7.0e19 (236); v2rhosigma and v2sigmatau half of Libxc's (−1.8e11
#     against −3.6e11 for 203)
#   restricted floor row n = 1, σ = 0, τ = 0: 203 v2sigma2, v2sigmatau, v2tau2 0.0 (Libxc
#     1.7e-4, 0.092, −208.2) and v2rhosigma, v2rhotau half of Libxc's; 233 and 236 every output
#     NaN except v2sigma2, v2sigmatau, v2tau2 0.0
#   polarized row 2 ((1.0, 0.001), (0.5, 1e-4, 1e-6), τ_β = 1e-3): 203 v2rhosigma_ββ 28570.63
#     against 28571.11 (1.7e-5), 233 v2sigma2 (8.1e-5), 450 v2rhosigma (3.3e-5), 236 v2rhosigma
#     (5.2e-5); 0.0 entries of Libxc are 1e-13 to 1e-8 in rustxc
#
# Kernels (step 4). The plain kernels below have no input validation, so a cell's time is a lower
# bound on the functional's. They take these forms:
#   - powers of n as compositions of n from one cube root (`_scan_cbrt`, `_scan_power`);
#   - exchange per channel in (n_σ, σ_σσ, τ_σ): F_x(s²) and f(w(t̃)) univariate then composed
#     once (`_scan_through`), h_x with one series division (1/γ); restricted as 2·e_α(n/2, σ/4, τ/2);
#     polarized as two channel series merged by `_tpss_x_merge`;
#   - correlation restricted as one 3-variable series, e_αβ^UEG = n·G₀(r_s) − n·G₁(2^(1/3)r_s);
#     polarized as the same-spin term of each channel in its own variables (merged by
#     `_tpss_x_merge`) plus the opposite-spin term G(E, Y, Z) = E·[g_αβ(Y) + h_αβ(Y, Z)], a series in
#     its own three variables combined with the pieces E = e_αβ^UEG, Y, Z by `_tpss_c_combine`;
#     e_αβ^UEG either by (A3) at every point (`:a3`) or as the plain difference n·ε_c − Σ n_σG₁ in
#     the dense loop with (A3) again in a second pass at the points with 2n_min/n < 1/64 (`:twopass`,
#     the share of `tpss_c`'s form 7, where the difference loses about eps·n_max/n_min ≈ 128 eps);
#   - the rules of spec section 7 as value moves; F_σ cut at q > X_F (`_scan_cutoff`).
#
# Measured on Apple M-series (aarch64 macOS, Julia 1.13.5, one thread, no fast-math):
#   - against Libxc (C functions, orders 0–2, Float64; the largest difference of a field relative
#     to its largest entry at the point) at the section-9 rows: ≤ 2.2e-12 in every cell and form;
#     at 2000 drawn grid points per spin case: m06l_x restricted 1.1e-10 (v2tau2), m06l_c
#     restricted 1.3e-8 (v2rhosigma at n = 4e-10), m06l_c polarized 4.4e-9 in all three forms
#     (v2rhotau at n_α = 3.1e-10); m06l_x polarized 15.1 at (n_α, n_β) = (5.6e-14, 501), the
#     known ζ-threshold difference of `mgga/mgga_x_m06_l.md` section 7 (Libxc treats a minority
#     channel below ε_ζ·n/2 as ε_ζ·n/2 when n > 9.007);
#   - code shape (`kernel_ir`): every timed loop has a vector body at full width (<2 x double>,
#     <4 x float> and wider) and calls nothing, orders 0–2, both types, every form;
#   - `proof()`: 66 signatures (30 kernels, 36 loops), 168 findings, 0 failing;
#   - elementary operations per point (`kernel_ops`, orders 0/1/2, Float64; Float32): xr
#     97/265/564; 97/262/555, cr_ 244/560/1165; 231/536/1130, xp 93/300/933; 93/308/939, cp_a3
#     542/1053/3522; 492/1485/3095, cp_plain (the dense loop of `:twopass`) 424/821/3039;
#     386/875/2580.
#
# Timing (`xcjob --timing`, 6 interleaved rounds, 1e6 points drawn as the bench draws the cells of
# FUNCTIONALS positions 24 and 25; Libxc 7.0.0 -O3 -mcpu=native and rustxc 7.1.2 in Float64 on the
# same points for both types). ns per point (median), then the speed-up reference/kernel as
# median [min, max] over the rounds:
#                                            ns |  vs Libxc            |  vs rustxc
#   m06l_x restricted plain   0 Float64    4.7 |  2.68 [ 2.67,  2.69] |   9.82 [  9.77,   9.84]
#   m06l_x restricted plain   1 Float64   13.0 |  2.39 [ 2.39,  2.40] |   3.57 [  3.55,   3.58]
#   m06l_x restricted plain   2 Float64   22.2 |  5.02 [ 5.02,  5.07] |  37.05 [ 36.92,  37.07]
#   m06l_x polarized  plain   0 Float64    9.3 |  2.78 [ 2.77,  2.79] |   9.94 [  9.90,  10.03]
#   m06l_x polarized  plain   1 Float64   26.2 |  2.59 [ 2.58,  2.60] |   3.52 [  3.50,   3.52]
#   m06l_x polarized  plain   2 Float64   54.5 |  4.23 [ 4.21,  4.24] |  64.45 [ 64.24,  64.53]
#   m06l_c restricted plain   0 Float64   14.0 |  2.98 [ 2.93,  3.02] |   5.66 [  5.54,   5.68]
#   m06l_c restricted plain   1 Float64   24.8 |  3.18 [ 3.17,  3.18] |   3.21 [  3.18,   3.22]
#   m06l_c restricted plain   2 Float64   40.4 |  5.72 [ 5.70,  5.74] |  32.64 [ 32.63,  32.76]
#   m06l_c polarized  a3      0 Float64   33.6 |  2.13 [ 2.12,  2.15] |   7.83 [  7.83,   7.92]
#   m06l_c polarized  a3      1 Float64   66.7 |  2.08 [ 2.08,  2.10] |   3.95 [  3.95,   3.96]
#   m06l_c polarized  a3      2 Float64  134.0 |  3.97 [ 3.97,  4.01] |  73.32 [ 73.26,  73.38]
#   m06l_c polarized  twopass 0 Float64   26.5 |  2.70 [ 2.69,  2.72] |   9.92 [  9.92,  10.03]
#   m06l_c polarized  twopass 1 Float64   56.2 |  2.47 [ 2.47,  2.49] |   4.69 [  4.69,   4.70]
#   m06l_c polarized  twopass 2 Float64  115.8 |  4.60 [ 4.59,  4.64] |  84.85 [ 84.76,  84.93]
#   m06l_x restricted plain   0 Float32    2.3 |  5.37 [ 5.26,  5.42] |  19.77 [ 19.41,  19.85]
#   m06l_x restricted plain   1 Float32    6.4 |  4.88 [ 4.87,  4.89] |   7.29 [  7.25,   7.30]
#   m06l_x restricted plain   2 Float32   10.1 | 11.07 [11.03, 11.16] |  81.58 [ 81.19,  81.67]
#   m06l_x polarized  plain   0 Float32    4.6 |  5.60 [ 5.58,  5.62] |  20.02 [ 19.90,  20.05]
#   m06l_x polarized  plain   1 Float32   11.8 |  5.74 [ 5.73,  5.75] |   7.79 [  7.75,   7.80]
#   m06l_x polarized  plain   2 Float32   26.5 |  8.69 [ 8.66,  8.75] | 132.25 [131.78, 132.54]
#   m06l_c restricted plain   0 Float32    6.1 |  6.84 [ 6.81,  6.86] |  12.97 [ 12.92,  12.98]
#   m06l_c restricted plain   1 Float32   10.9 |  7.22 [ 7.19,  7.23] |   7.28 [  7.28,   7.30]
#   m06l_c restricted plain   2 Float32   18.7 | 12.43 [12.40, 12.55] |  70.73 [ 70.70,  71.03]
#   m06l_c polarized  a3      0 Float32   13.2 |  5.42 [ 5.41,  5.43] |  19.92 [ 19.88,  19.97]
#   m06l_c polarized  a3      1 Float32   28.9 |  4.83 [ 4.82,  4.95] |   9.12 [  9.12,   9.13]
#   m06l_c polarized  a3      2 Float32   62.3 |  8.54 [ 8.51,  8.56] | 157.67 [157.16, 158.10]
#   m06l_c polarized  twopass 0 Float32   11.8 |  6.07 [ 6.05,  6.08] |  22.30 [ 22.27,  22.36]
#   m06l_c polarized  twopass 1 Float32   25.6 |  5.47 [ 5.42,  5.59] |  10.30 [ 10.27,  10.49]
#   m06l_c polarized  twopass 2 Float32   54.1 |  9.83 [ 9.78,  9.88] | 181.54 [181.01, 181.85]
# Every cell is above the margins of 1.93 (Libxc) and 1.16 (rustxc); the least are m06l_c polarized
# a3 order 1 Float64 (2.08) and m06l_c restricted order 1 Float64 against rustxc (3.18). The
# two-pass form is faster than (A3) at every point by a3/twopass 1.27 (order 0), 1.19 (1), 1.16 (2)
# in Float64 and 1.12, 1.13, 1.15 in Float32 (per-round medians); two timings of (A3) in one child
# agree within 0.6 % (A/A, every round).


module M06Kernels

    using PureXC, PureTaylor
    using PureTaylor: compose
    const StrictMode = Base.require(Base.PkgId(Base.UUID("0e98b4f4-d0e6-42ac-af0a-707c24852f32"), "StrictMode"))
    const PX = PureXC

    export CELLS, fields, cell_outputs, kernel, run_cell!, loop_r!, loop_p!, loop_raised!, xr, xp, cr_, cp_a3, cp_plain,
        cp_raised_test, KERNEL_SIGS

    const BIG = 256

    # Constants of spec sections 3 and 6: each derived one in 256-bit BigFloat, rounded once to T;
    # the printed parameters as their Float64 values converted to T.
    function m06_constants(::Type{T}) where {T}
        e = setprecision(BigFloat, BIG) do
            π2 = big(π)^2
            CF = 3 * cbrt(6 * π2)^2 / 5
            (;
                CF, K = CF / 2, cx6 = 3 * cbrt(6 / big(π)) / 4, cs = 1 / (4 * cbrt(6 * π2)^2),
                c13 = cbrt(big(2)), c23 = cbrt(big(4)), c43 = cbrt(big(16)),
                cr = cbrt(3 / (4 * big(π))), scr = sqrt(cbrt(3 / (4 * big(π)))),
            )
        end
        p = (;
            a = (0.3987756, 0.2548219, 0.3923994, -2.103655, -6.302147, 10.97615, 30.97273, -23.18489, -56.7348, 21.60364, 34.21814, -9.049762),
            d = (0.6012244, 0.004748822, -0.008635108, -9.308062e-6, 4.482811e-5, 0.0),
            αx = 0.00186726, κ = 0.804, μ = 0.2195149727645171,
            css = (0.5349466, 0.539662, -31.61217, 51.49592, -29.19613),
            cab = (0.6042374, 177.6783, -251.3252, 76.35173, -12.55699),
            dss = (0.4650534, 0.1617589, 0.1833657, 0.00046921, -0.004990573, 0.0),
            dab = (0.3957626, -0.5614546, 0.01403963, 0.0009831442, -0.003577176, 0.0),
            γss = 0.06, γab = 0.0031, αss = 0.00515088, αab = 0.00304966, cD = 1.0e-10,
        )
        cv(x) = x isa Tuple ? map(cv, x) : convert(T, x)
        return merge(map(T, e), map(cv, p))
    end
    const C64, C32 = m06_constants(Float64), m06_constants(Float32)
    @inline consts(::Type{Float64}) = C64
    @inline consts(::Type{Float32}) = C32
    const PW64, PW32 = PX.lda_c_pw_mod(Float64), PX.lda_c_pw_mod(Float32)
    @inline pwmod(::Type{Float64}) = PW64
    @inline pwmod(::Type{Float32}) = PW32

    # Thresholds (spec section 7): exchange n_thr, σ floor; correlation n_thr, σ floor; τ_thr; ε_ζ.
    @inline xthr(::Type{T}) where {T} = (T(1.0e-15), max(T(1.0000000000000027e-20)^2, floatmin(T)), T(1.0e-20))
    @inline cthr(::Type{T}) where {T} = (T(1.0e-12), max(T(1.0000000000000021e-16)^2, floatmin(T)), T(1.0e-20))
    @inline zthr(::Type{Float64}) = 2.220446049250313e-16
    @inline zthr(::Type{Float32}) = eps(Float32)

    @inline vtype(x) = typeof(value(x))
    @inline order(::Taylor{N, K}) where {N, K} = K
    @inline order(::Real) = 0

    # Rules 3 and 4 at the density n: τ to τ_thr, σ to the floor, then σ ≤ 8nτ, value moves.
    @inline function floors(n, σ, τ, sfl, tthr)
        t = PX._raise(τ, tthr)
        g = PX._raise(σ, sfl)
        return PX._mgga_cap(g, value(n), value(t)), t
    end

    # x² = σn^(−8/3) and t̃ = τn^(−5/3) from the cube root c of n (y = 1/c).
    @inline function xt(n, σ, τ, c, y)
        R = vtype(n)
        y2 = y * y
        ix = y2 * y
        y4 = y2 * y2
        x2 = if R === Float32
            m = PX._scan_power(n, convert(R, -4) / 3, y4, ix)
            (σ * m) * m
        else
            σ * PX._scan_power(n, convert(R, -8) / 3, y4 * y4, ix)
        end
        t = τ * PX._scan_power(n, convert(R, -5) / 3, y4 * y, ix)
        return x2, t, ix
    end

    # h of (X5): d₀/γ + (d₁y + d₂z)/γ² + (d₃y² + d₄yz + d₅z²)/γ³, γ = 1 + α(y + z), one division.
    @inline function vs98(α, d, y, z)
        ig = inv(1 + α * (y + z))
        return ig * (d[1] + ig * ((d[2] * y + d[3] * z) + ig * ((d[4] * y) * y + (d[5] * y) * z + (d[6] * z) * z)))
    end

    # Σ c_i x^(i−1) by Horner's rule, inlined (Base's evalpoly on a series is a call).
    @inline horner(x, c::Tuple{Any}) = c[1] + zero(x)
    @inline horner(x, c::Tuple) = c[1] + x * horner(x, Base.tail(c))

    # g of (C4): Σ c_i u^i, u = γy/(1 + γy), univariate then composed.
    @inline b97(c, γ, y) = PX._scan_through(@inline(v -> (u = (γ * v) / (1 + γ * v); horner(u, c))), y)

    # F_σ of (C7) as a function of t̃: −expm1(−(2t̃/c_D)²), 1 with every derivative 0 for q > X_F.
    @inline function fermi(t, cD, X)
        q = (2 * t / cD)^2
        cut = !(value(q) <= X)
        F = -fast_expm1(-ifelse(cut, zero(q), q))
        return ifelse(cut, one(F), F)
    end

    # ---------------------------------------------------------------------------------------------
    # Exchange.
    # ---------------------------------------------------------------------------------------------

    # e_σ of (X6) at a channel's (n, σ, τ) after rules 3–4.
    @inline function x_channel_term(n, σ, τ)
        R = vtype(n)
        c = consts(R)
        n0 = value(n)
        cn, y = PX._scan_cbrt(n0, Val(order(n)))
        x2, t, ix = xt(n, σ, τ, cn, y)
        κμ, κ, μ, K, a = c.κ * c.μ, c.κ, c.μ, c.K, c.a
        Fx = PX._scan_through(@inline(u -> 1 + (κμ * u) / (κ + μ * u)), x2 * c.cs)
        fw = PX._scan_through(@inline(s -> horner((K - s) / (K + s), a)), t)
        h = vs98(c.αx, c.d, x2, 2 * t - c.CF)
        return -c.cx6 * (PX._scan_power(n, convert(R, 4) / 3, n0 * cn, ix) * (Fx * fw + h))
    end

    # A channel with rules 2–4: zero at n_σ ≤ n_thr (the density is raised to n_thr only to keep the
    # cube root in its domain).
    @inline function x_channel(ρ, σ, τ)
        R = vtype(ρ)
        nthr, sfl, tthr = xthr(R)
        n = PX._raise(ρ, nthr)
        g, t = floors(n, σ, τ, sfl, tthr)
        v = x_channel_term(n, g, t)
        return ifelse(value(ρ) <= nthr, zero(v), v)
    end

    # Restricted: rules 3–4 on the totals, then 2·e_α(n/2, σ/4, τ/2).
    @inline function x_restricted(ρ, σ, τ)
        R = vtype(ρ)
        nthr, sfl, tthr = xthr(R)
        n = PX._raise(ρ, 2 * nthr)
        g, t = floors(n, σ, τ, sfl, tthr)
        v = 2 * x_channel_term(n / 2, g / 4, t / 2)
        return ifelse(value(ρ) / 2 <= nthr, zero(v), v)
    end

    # ---------------------------------------------------------------------------------------------
    # Correlation.
    # ---------------------------------------------------------------------------------------------

    # A channel's same-spin pieces at (n, σ, τ) after rules 2–4: (x², z, D, F, G₁(r_s(n))).
    @inline function c_channel_parts(n, σ, τ)
        R = vtype(n)
        c = consts(R)
        n0 = value(n)
        cn, y = PX._scan_cbrt(n0, Val(order(n)))
        x2, t, ix = xt(n, σ, τ, cn, y)
        rs = c.cr * PX._scan_power(n, -one(R) / 3, y, ix)
        r = c.scr * PX._scan_power(n, -one(R) / 6, fast_sqrt(y), ix)
        G1 = PX._pw92_G(rs, r, pwmod(R).params[2])
        p = (8 * n) * τ
        D = PX._scan_value_as(1 - σ / p, 1 - value(σ) / ((8 * n0) * value(τ)))
        cD, X = c.cD, PX._scan_cutoff(R)
        F = PX._scan_through(@inline(s -> fermi(s, cD, X)), t)
        return x2, 2 * t - c.CF, D, F, G1
    end

    # e_σσ^UEG[g_σσF + h_σσ]D of (C9).
    @inline function c_same(n, x2, z, D, F, G1)
        c = consts(vtype(n))
        return ((n * G1) * ((b97(c.css, c.γss, x2) * F + vs98(c.αss, c.dss, x2, z)) * D))
    end

    # [g_αβ(Y) + h_αβ(Y, Z)] of (C9).
    @inline c_opp(Y, Z, c) = b97(c.cab, c.γab, Y) + vs98(c.αab, c.dab, Y, Z)

    # Restricted (C9) after rules 1–5 (screening at n/2 ≤ n_thr).
    @inline function c_restricted(ρ, σ, τ)
        R = vtype(ρ)
        c = consts(R)
        nthr, sfl, tthr = cthr(R)
        n = PX._raise(ρ, nthr)
        g, t = floors(n, σ, τ, sfl, tthr)
        nh = n / 2
        x2, z, D, F, G1 = c_channel_parts(nh, g / 4, t / 2)
        rs1 = c.cr * PX._scan_power(n, -one(R) / 3, inv(PX._scan_cbrt(value(n), Val(order(n)))[1]), inv(value(n)))
        G0 = PX._pw92_G(rs1, fast_sqrt(rs1), pwmod(R).params[1])
        scr = value(ρ) / 2 <= nthr
        ess = nh * G1
        E = n * G0 - ifelse(scr, zero(ess), 2 * ess)
        same = 2 * c_same(nh, x2, z, D, F, G1)
        v = E * c_opp(2 * x2, 2 * z, c) + ifelse(scr, zero(same), same)
        return ifelse(value(ρ) < nthr, zero(v), v)
    end

    # x² and z of a channel in another set of variables, from its cube root.
    @inline function c_xz(n, σ, τ)
        R = vtype(n)
        n0 = value(n)
        cn, y = PX._scan_cbrt(n0, Val(order(n)))
        x2, t, _ = xt(n, σ, τ, cn, y)
        return x2, 2 * t - consts(R).CF
    end

    # `x` in the series type of x + y (the sum with zeros is exact).
    @inline like(x, y) = x + zero(y)

    # G(r_s(n); set 1) from the cube root of n.
    @inline function g1_of(n)
        R = vtype(n)
        c = consts(R)
        n0 = value(n)
        y = inv(PX._scan_cbrt(n0, Val(order(n)))[1])
        ix = inv(n0)
        rs = c.cr * PX._scan_power(n, -one(R) / 3, y, ix)
        r = c.scr * PX._scan_power(n, -one(R) / 6, fast_sqrt(y), ix)
        return PX._pw92_G(rs, r, pwmod(R).params[2]), rs, r
    end

    # G(x) − G(y) of PW92 at r_s = x and y, without cancellation (TPSS correlation's form 7).
    @inline function g_difference(x, rx, y, ry, dxy, (A, α₁, β₁, β₂, β₃, β₄))
        Qx = rx * (β₁ + rx * (β₂ + rx * (β₃ + rx * β₄)))
        Qy = ry * (β₁ + ry * (β₂ + ry * (β₃ + ry * β₄)))
        s = rx + ry
        dQ = (dxy / s) * (β₁ + β₂ * s + β₃ * (rx * rx + rx * ry + ry * ry) + β₄ * (s * (rx * rx + ry * ry)))
        dL = fast_log1p((-dQ / ((2A * Qx) * Qy)) / (1 + inv(2A * Qy)))
        return -2A * ((α₁ * dxy) * fast_log1p(inv(2A * Qx)) + (1 + α₁ * y) * dL)
    end

    # e_αβ^UEG of (A3) at the raised channels a and b (screening add-back by the caller):
    # n·D_PW + n_o·[G₁(r_s(n_m)) − G₁(r_s(n_o))], m the larger channel.
    @inline function ueg_a3(a, b, G1a, rsa, ra, G1b, rsb, rb)
        R = vtype(a)
        c = consts(R)
        pw = pwmod(R)
        alarger = value(a) >= value(b)
        nm = ifelse(alarger, like(a, b), like(b, a))
        no = ifelse(alarger, like(b, a), like(a, b))
        rsm = ifelse(alarger, like(rsa, rsb), like(rsb, rsa))
        rm = ifelse(alarger, like(ra, rb), like(rb, ra))
        εm = ifelse(alarger, like(G1a, G1b), like(G1b, G1a))
        εo = ifelse(alarger, like(G1b, G1a), like(G1a, G1b))
        n = a + b
        n0 = value(n)
        u = 2 * no / n
        half, third = inv(convert(R, 2)), inv(convert(R, 3))
        l = fast_log1p(u * -half)
        rs = c.cr * PX._scan_power(n, -one(R) / 3, inv(PX._scan_cbrt(n0, Val(order(n)))[1]), inv(n0))
        dx = rsm * fast_expm1(l * third)
        r = fast_sqrt(rs)
        ε0 = PX._pw92_G(rs, r, pw.params[1])
        ε1 = PX._pw92_G(rs, r, pw.params[2])
        αc = -PX._pw92_G(rs, r, pw.params[3])
        dε1 = g_difference(rs, r, rsm, rm, dx, pw.params[2])
        c43 = c.c43
        omf = (-c43 * fast_expm1(l * (4 * third)) - PX._zeta_pow43(u, zthr(R))) * inv(c43 - 2)
        f = 1 - omf
        ζ = 1 - u
        omz4 = (u * (2 - u)) * (1 + ζ * ζ)
        dpw = dε1 + (ε0 - ε1) * (omf + f * omz4) + (αc * f) * omz4 * inv(pw.fz20)
        return n * dpw + no * (εm - εo)
    end

    # e_αβ^UEG as the plain difference n·ε_c(r_s, ζ) − n_αG₁(r_s,α) − n_βG₁(r_s,β).
    @inline function ueg_plain(a, b, G1a, G1b)
        R = vtype(a)
        n = a + b
        n0 = value(n)
        ζ, up, um = PX._zeta_parts(a, b)
        rs = consts(R).cr * PX._scan_power(n, -one(R) / 3, inv(PX._scan_cbrt(n0, Val(order(n)))[1]), inv(n0))
        ε = PX._pw92_eps(pwmod(R), rs, ζ, value(up), value(um), zthr(R))
        return n * ε - (a * G1a + b * G1b)
    end

    # Channel seeds: n at itself (at least n_thr), σ at max(σ_unif-scale, |σ|), τ at max(τ, τ_unif).
    @inline function cseeds(n::T, σ::T, τ::T, nthr::T) where {T}
        m = floatmin(T)
        nr = max(n, nthr)
        return (nr, max(σ, PX._sigma_size(2nr) / 4, m), max(τ, PX._tau_size(2nr) / 2, m))
    end
    @inline function rseeds(n::T, σ::T, τ::T, nthr::T) where {T}
        m = floatmin(T)
        nr = max(n, nthr)
        return (nr, max(σ, PX._sigma_size(nr), m), max(τ, PX._tau_size(nr), m))
    end

    # The same-spin terms of both channels, merged into the seven-input layout.
    # A screened channel's term is zero.
    @inline function c_same_channel(::Val{K}, x::NTuple{3, R}, s::NTuple{3, R}, scr::Bool) where {K, R}
        v = PX._seed(Val(K), x, s)
        x2, z, D, F, G1 = c_channel_parts(v[1], v[2], v[3])
        d = derivatives(c_same(v[1], x2, z, D, F, G1), map(inv, s))
        return map(q -> ifelse(scr, zero(q), q), d)
    end
    @inline c_same_merged(::Val{K}, x::NTuple{7}, s::NTuple{7}, scra::Bool, scrb::Bool) where {K} = PX._tpss_x_merge(
        Val(K), c_same_channel(Val(K), (x[1], x[3], x[6]), (s[1], s[3], s[6]), scra),
        c_same_channel(Val(K), (x[2], x[5], x[7]), (s[2], s[5], s[7]), scrb)
    )

    # Polarized (C9) after rules 1–5 at the raw inputs x (ρα, ρβ, σαα, σαβ, σββ, τα, τβ); `form`
    # :a3 or :plain for e_αβ^UEG.
    @inline function c_polarized(::Val{K}, ::Val{form}, x0::NTuple{7, R}) where {K, form, R}
        c = consts(R)
        nthr, sfl, tthr = cthr(R)
        a0, b0 = max(x0[1], nthr), max(x0[2], nthr)
        ga, ta = floors(a0, x0[3], x0[6], sfl, tthr)
        gb, tb = floors(b0, x0[5], x0[7], sfl, tthr)
        x = (a0, b0, ga, x0[4], gb, ta, tb)
        sa, sb = cseeds(a0, ga, ta, nthr), cseeds(b0, gb, tb, nthr)
        s = (sa[1], sb[1], sa[2], max(abs(x0[4]), floatmin(R)), sb[2], sa[3], sb[3])
        scra, scrb = x0[1] <= nthr, x0[2] <= nthr
        same = c_same_merged(Val(K), x, s, scra, scrb)
        v = PX._seed(Val(K), x, s)
        a, b = v[1], v[2]
        xa, za = c_xz(a, v[3], v[6])
        xb, zb = c_xz(b, v[5], v[7])
        G1a, rsa, ra = g1_of(a)
        G1b, rsb, rb = g1_of(b)
        E = if form === :a3
            ueg_a3(a, b, G1a, rsa, ra, G1b, rsb, rb)
        else
            ueg_plain(a, b, G1a, G1b)
        end
        ea, eb = a * G1a, b * G1b
        E = E + ifelse(scra, like(ea, eb), zero(like(ea, eb))) + ifelse(scrb, like(eb, ea), zero(like(eb, ea)))
        Y, Z = xa + xb, za + zb
        u = (E, Y, Z)
        m = floatmin(R)
        cs = (max(abs(value(E)), m), max(abs(value(Y)), one(R)), max(abs(value(Z)), one(R)))
        w = PX._seed(Val(K), map(value, u), cs)
        G = w[1] * c_opp(w[2], w[3], c)
        opp = PX._tpss_c_combine(Val(K), G, ntuple(@inline(i -> u[i] * inv(cs[i])), Val(3)), map(inv, s))
        # ntuple with a Val length: `map` over two tuples longer than 32 is not inferred.
        d = ntuple(@inline(i -> opp[i] + same[i]), Val(length(same)))
        cut = (x0[1] + x0[2]) < nthr
        e1 = d[1] * ((x0[1] + x0[2]) / (a0 + b0))
        return ntuple(i -> ifelse(cut, zero(R), i == 1 ? e1 : d[i]), Val(length(d)))
    end

    # ---------------------------------------------------------------------------------------------
    # Kernels: the derivative tuple of a point (multi-index order over 3 or 7 inputs, orders 0–K).
    # ---------------------------------------------------------------------------------------------

    @inline function xr(::Val{K}, n::T, σ::T, τ::T) where {K, T}
        s = rseeds(n, σ, τ, 2 * xthr(T)[1])
        return derivatives(x_restricted(PX._seed(Val(K), (n, σ, τ), s)...), map(inv, s))
    end
    @inline function xch(::Val{K}, n::T, σ::T, τ::T) where {K, T}
        s = cseeds(n, σ, τ, xthr(T)[1])
        return derivatives(x_channel(PX._seed(Val(K), (n, σ, τ), s)...), map(inv, s))
    end
    @inline xp(::Val{K}, ra::T, rb::T, saa::T, sab::T, sbb::T, ta::T, tb::T) where {K, T} =
        PX._tpss_x_merge(Val(K), xch(Val(K), ra, saa, ta), xch(Val(K), rb, sbb, tb))
    @inline function cr_(::Val{K}, n::T, σ::T, τ::T) where {K, T}
        s = rseeds(n, σ, τ, cthr(T)[1])
        return derivatives(c_restricted(PX._seed(Val(K), (n, σ, τ), s)...), map(inv, s))
    end
    @inline cp_a3(::Val{K}, ra::T, rb::T, saa::T, sab::T, sbb::T, ta::T, tb::T) where {K, T} =
        c_polarized(Val(K), Val(:a3), (ra, rb, saa, sab, sbb, ta, tb))
    @inline cp_plain(::Val{K}, ra::T, rb::T, saa::T, sab::T, sbb::T, ta::T, tb::T) where {K, T} =
        c_polarized(Val(K), Val(:plain), (ra, rb, saa, sab, sbb, ta, tb))
    # The points of the second pass of the two-pass form: 2n_min/n < 1/64.
    @inline cp_raised_test(ra::T, rb::T) where {T} = 2 * min(ra, rb) < (ra + rb) / 64

    # ---------------------------------------------------------------------------------------------
    # Output layout and loops (as `test/scans/scan_switch.jl`).
    # ---------------------------------------------------------------------------------------------

    # The derivative tuple `d` as the tuple of output fields in Libxc's layout: restricted (N = 3)
    # each entry its own field; polarized (N = 7, groups ρ = 1:2, σ = 3:5, τ = 6:7) the field of
    # each split over (ρ, σ, τ), in Libxc's component order.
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

    # Stores of every field at point j, round robin (component t of every field before t + 1).
    @generated function store_rr!(ps::Tuple, f::Tuple, j)
        stores = Expr[]
        V = f.parameters
        for t in 1:maximum(fieldcount, V), i in eachindex(V)
            c = fieldcount(V[i])
            t <= c && push!(stores, :(unsafe_store!(ps[$i], f[$i][$t], $c * (j - 1) + $t)))
        end
        return Expr(:block, Expr(:meta, :inline), stores..., :(return nothing))
    end

    function cell_outputs(::Type{T}, spin, K, npoints) where {T}
        N = spin === :restricted ? 3 : 7
        rows = map(length, fields(Val(N), Val(K), ntuple(_ -> zero(T), binomial(N + K, K))))
        return Tuple(Matrix{T}(undef, r, npoints) for r in rows)
    end

    # Dense loops through raw pointers under `@simd ivdep`, as PureXC's dense point loop (no checks
    # inside; the arrays are freshly allocated, disjoint and sized for the points).
    @noinline function loop_r!(out::Tuple, g::F, ::Val{K}, n::Vector{T}, σ::Vector{T}, τ::Vector{T}) where {T, F, K}
        ps, pn, pσ, pτ = map(pointer, out), pointer(n), pointer(σ), pointer(τ)
        GC.@preserve out n σ τ begin
            @simd ivdep for j in 1:length(n) # noidiom
                d = g(Val(K), unsafe_load(pn, j), unsafe_load(pσ, j), unsafe_load(pτ, j))
                store_rr!(ps, fields(Val(3), Val(K), d), j)
            end
        end
        return out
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

    # The second pass of the two-pass form: the points of `cp_raised_test` again by (A3).
    @noinline function loop_raised!(out::Tuple, ::Val{K}, ρ::Matrix{T}, σ::Matrix{T}, τ::Matrix{T}) where {T, K}
        ps, pρ, pσ, pτ = map(pointer, out), pointer(ρ), pointer(σ), pointer(τ)
        GC.@preserve out ρ σ τ begin
            for j in 1:size(ρ, 2)
                ra, rb = unsafe_load(pρ, 2j - 1), unsafe_load(pρ, 2j)
                cp_raised_test(ra, rb) || continue
                d = cp_a3(
                    Val(K), ra, rb, unsafe_load(pσ, 3j - 2), unsafe_load(pσ, 3j - 1),
                    unsafe_load(pσ, 3j), unsafe_load(pτ, 2j - 1), unsafe_load(pτ, 2j),
                )
                store_rr!(ps, fields(Val(7), Val(K), d), j)
            end
        end
        return out
    end

    # (f, spin, form) → kernel; :twopass is cp_plain in the dense loop and then `loop_raised!`.
    kernel(f, spin, form) = f === :x ? (spin === :restricted ? xr : xp) :
        spin === :restricted ? cr_ : form === :a3 ? cp_a3 : cp_plain
    function run_cell!(out, f, spin, form, ::Val{K}, x) where {K}
        g = kernel(f, spin, form)
        spin === :restricted && return loop_r!(out, g, Val(K), x...)
        loop_p!(out, g, Val(K), x...)
        f === :c && form === :twopass && loop_raised!(out, Val(K), x...)
        return out
    end

    # The timed instantiations, declared so that the policy judges them.
    const CELLS = [
        (T, f, spin, form, K) for T in (Float64, Float32) for (f, spin, form) in
            ((:x, :restricted, :plain), (:x, :polarized, :plain), (:c, :restricted, :plain), (:c, :polarized, :a3), (:c, :polarized, :twopass))
            for K in 0:2
    ]
    inputs_of(T, spin) = spin === :restricted ? (Vector{T}, Vector{T}, Vector{T}) : (Matrix{T}, Matrix{T}, Matrix{T})
    outs_of(T, spin, K) = typeof(cell_outputs(T, spin, K, 1))
    const R_LOOPS = unique([(outs_of(T, s, K), typeof(kernel(f, s, fm)), Val{K}, inputs_of(T, s)...) for (T, f, s, fm, K) in CELLS if s === :restricted])
    const P_LOOPS = unique([(outs_of(T, s, K), typeof(kernel(f, s, fm)), Val{K}, inputs_of(T, s)...) for (T, f, s, fm, K) in CELLS if s === :polarized])
    const RAISED_LOOPS = [(outs_of(T, :polarized, K), Val{K}, inputs_of(T, :polarized)...) for T in (Float64, Float32) for K in 0:2]
    const R_KERNELS = [(Val{K}, T, T, T) for T in (Float64, Float32) for K in 0:2]
    const P_KERNELS = [(Val{K}, T, T, T, T, T, T, T) for T in (Float64, Float32) for K in 0:2]
    const KERNEL_SIGS = vcat(
        [(k, s) for k in (xr, cr_) for s in R_KERNELS], [(k, s) for k in (xp, cp_a3, cp_plain) for s in P_KERNELS],
        [(loop_r!, s) for s in R_LOOPS], [(loop_p!, s) for s in P_LOOPS], [(loop_raised!, s) for s in RAISED_LOOPS],
    )
    const NPOL = length(P_LOOPS)
    StrictMode.@strict_function signatures = R_LOOPS loop_r!
    StrictMode.@strict_function signatures = P_LOOPS loop_p!
    StrictMode.@strict_function signatures = RAISED_LOOPS loop_raised!
    for k in (:xr, :cr_)
        @eval StrictMode.@strict_function signatures = R_KERNELS $k
    end
    for k in (:xp, :cp_a3, :cp_plain)
        @eval StrictMode.@strict_function signatures = P_KERNELS $k
    end

    # Last statements: the policy checks the methods defined above it, and :noalloc only on names ending in !.
    StrictMode.@strict_policy (:typestable, :noboxing)
    StrictMode.@strict_policy :noalloc only = r"!$"

end

using PureXC, PureTaylor, Printf
using .M06Kernels
const PX = PureXC
isdefined(Main, :grid_points) || include(joinpath(@__DIR__, "..", "libxc", "grid.jl"))

# The bench's helpers (draw, Libxc's C functions through `xclib.jl`, time_cell), where the bench
# environment is on the load path.
if !isdefined(Main, :Bench) && !isnothing(Base.find_package("Libxc"))
    @eval module Bench
    const PX = Main.PureXC
    include(joinpath(dirname(dirname(@__DIR__)), "bench", "libxc_speed.jl"))
    end
end

const IDS = (x = :mgga_x_m06_l, c = :mgga_c_m06_l)
# The draw positions of m06l_x and m06l_c in the bench's FUNCTIONALS (after "scan"), which seed each
# cell's draw.
const POSITION = (x = 24, c = 25)

thr_of(f, ::Type{T}) where {T} = (;
    thresholds = f === :x ? PX.default_thresholds(T, 1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16) :
        PX.default_thresholds(T, 1.0e-12, 1.0000000000000021e-16, 2.220446049250313e-16),
    tau = T(1.0e-20),
)
to32(p) = map(x -> x isa Tuple ? Float32.(x) : Float32(x), p)

# The bench's two populations of a functional and spin case: grid points above the Float64
# thresholds, and those of them above the Float32 thresholds.
function populations(f, spin)
    above = filter(p -> is_above(p, thr_of(f, Float64)), grid_points(:mgga, spin))
    return (; f64 = above, f32 = filter(p -> is_above(to32(p), thr_of(f, Float32)), above))
end

# The inputs of a cell, drawn as the bench draws them.
function cell_inputs(f, spin, prec, npoints)
    pops = populations(f, spin)
    T = prec == "Float64" ? Float64 : Float32
    pop = prec == "Float64" ? pops.f64 : pops.f32
    return Bench.draw(pop, npoints, T, spin, Bench.cell_seed(POSITION[f], spin === :restricted ? 1 : 2, prec))
end

# ---------------------------------------------------------------------------------------------
# References (step 2).
# ---------------------------------------------------------------------------------------------

columns(a) = ndims(a) == 1 ? reshape(a, 1, :) : a

# Libxc-layout outputs of orders 0 to 2 at the points `pop` (one spin case) from the C library `L`
# (nothing: Libxc.jl), as a NamedTuple of matrices (components × points), Laplacian fields dropped.
function lib_outputs(L, id, pop)
    LX = Base.require(Main, :Libxc)
    spin = pop[1][1] isa Tuple ? :polarized : :restricted
    x = Bench.arrays(pop, eachindex(pop), Float64, spin)
    o = Bench.libxc_outputs(spin, :mgga, 2, length(pop); lapl = !isnothing(L))
    Base.invokelatest(Bench.reference_run(LX, L, id, spin === :restricted ? 1 : 2, 2, x, o))
    ks = filter(k -> !occursin("lapl", string(k)), collect(keys(o)))
    return NamedTuple{Tuple(ks)}(Tuple(columns(o[k]) for k in ks))
end

# The largest difference of `b` from `a` per field at point j, relative to the field's largest
# |entry| at the point.
fielddiff(a, b, j) = Dict(f => (m = maximum(abs, view(a[f], :, j)); iszero(m) ? 0.0 : maximum(abs.(view(a[f], :, j) .- view(b[f], :, j))) / m) for f in keys(a))

# Section-9 rows of the four specs (`mgga_x_m06_l.md`, `mgga_c_m06_l.md`, `hyb_mgga_x_m06_2x.md`,
# `mgga_c_m06_2x.md`).
const ROWS_L = [
    (1.0e-6, 1.0e-14, 2.0e-9), (0.01, 0.001, 0.02), (1.0, 0.5, 3.0), (100.0, 1.0e4, 7000.0), (1.0, 0.0, 0.0),
    ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (2.0, 1.0e-3)),
]
const ROWS_2X = [
    (1.0e-6, 1.0e-14, 1.0e-8), (0.01, 0.001, 0.05), (1.0, 0.5, 3.0), (100.0, 1.0e4, 1.0e4), (1.0, 0.0, 0.0),
    ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (1.5, 1.0e-3)),
]

function references()
    LX = Base.require(Main, :Libxc)
    LL, RL = Bench.XCLib(ENV["PUREXC_LIBXC_LIB"]), Bench.XCLib(ENV["PUREXC_RUSTXC_LIB"])
    println("Libxc C ", Bench.xclib_version(LL), "; rustxc ", Bench.xclib_version(RL))
    ids = (:mgga_x_m06_l, :mgga_c_m06_l, :hyb_mgga_x_m06_2x, :mgga_c_m06_2x)
    for id in ids, nspin in (1, 2)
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
    rows = (ROWS_L, ROWS_L, filter(!=((1.0, 0.0, 0.0)), ROWS_2X), ROWS_2X)
    for (id, rs0) in zip(ids, rows), spin in (:restricted, :polarized)
        rs = filter(p -> (p[1] isa Tuple) == (spin === :polarized), rs0)
        lx, rx, jx = lib_outputs(LL, id, rs), lib_outputs(RL, id, rs), lib_outputs(nothing, id, rs)
        for j in eachindex(rs)
            d, dj = fielddiff(lx, rx, j), fielddiff(lx, jx, j)
            bad = sort([k for (k, v) in d if !(v <= 1.0e-6)])
            @printf("§9 %-18s %-10s row %d: rustxc vs Libxc worst %.2e; Libxc C vs Libxc.jl %.2e\n", id, spin, j, maximum(values(d)), maximum(values(dj)))
            for k in bad
                println("    ", k, ": Libxc ", lx[k][:, j], ", rustxc ", rx[k][:, j])
            end
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Kernels against Libxc (C functions), orders 0–2 in Float64, at the section-9 rows and at
# `npoints` drawn grid points per spin case: the largest difference per field relative to the
# field's largest entry at the point. Libxc's zk is compared as zk·n.
# ---------------------------------------------------------------------------------------------

function kernel_layout(f, spin, form, pts)
    x = Bench.arrays(pts, eachindex(pts), Float64, spin)
    o = cell_outputs(Float64, spin, 2, length(pts))
    run_cell!(o, f, spin, form, Val(2), x)
    n = spin === :restricted ? x[1] : vec(sum(x[1]; dims = 1))
    ks = (:zk, :vrho, :vsigma, :vtau, :v2rho2, :v2rhosigma, :v2rhotau, :v2sigma2, :v2sigmatau, :v2tau2)
    return NamedTuple{ks}(Tuple(k === :zk ? o[1] ./ n' : o[i] for (i, k) in enumerate(ks)))
end

function check_kernels(npoints = 2000)
    LL = Bench.XCLib(ENV["PUREXC_LIBXC_LIB"])
    for f in (:x, :c), spin in (:restricted, :polarized)
        forms = f === :c && spin === :polarized ? (:a3, :twopass, :plain) : (:plain,)
        rows = filter(p -> (p[1] isa Tuple) == (spin === :polarized), ROWS_L)
        pop = populations(f, spin).f64
        grid = [pop[i] for i in rand(Bench.Xoshiro(7), eachindex(pop), npoints)]
        for (label, pts) in (("§9 rows", rows), ("grid", grid))
            lx = lib_outputs(LL, IDS[f], pts)
            for form in forms
                kx = kernel_layout(f, spin, form, pts)
                worst = Dict(k => (0.0, 0) for k in keys(lx))
                for j in eachindex(pts), (k, v) in fielddiff(lx, kx, j)
                    v > worst[k][1] && (worst[k] = (v, j))
                end
                (k, (v, j)) = argmax(p -> p[2][1], collect(worst))
                @printf("m06l_%s %-10s %-8s %-7s: worst field %-10s %.2e at %s\n", f, spin, form, label, k, v, pts[j])
            end
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------------------------
# Code shape: for each timed loop, whether its optimized IR has a vector body, the vector types
# in it, and the calls it makes (LLVM intrinsics excluded). Run at the default --check-bounds.
# ---------------------------------------------------------------------------------------------

function kernel_ir()
    InteractiveUtils = Base.require(Base.PkgId(Base.UUID("b77e0a4c-d291-57a0-90e8-8db25a27a240"), "InteractiveUtils"))
    for (fn, sig) in KERNEL_SIGS
        fn in (loop_r!, loop_p!) || continue
        ir = sprint(io -> InteractiveUtils.code_llvm(io, fn, sig; debuginfo = :none))
        i = findfirst("vector.body:", ir)
        body = isnothing(i) ? "" : ir[first(i):end]
        j = findfirst("\n\n", body)
        body = isnothing(j) ? body : body[1:first(j)]
        widths = join(sort(unique(m.match for m in eachmatch(r"<\d+ x (double|float)>", body))), ",")
        calls = filter(c -> !startswith(c, "llvm."), unique(m.captures[1] for m in eachmatch(r"call [^@\n]*@(\"[^\"]+\"|[\w\.\$]+)", ir)))
        @printf("%-8s %-40s %s %s: vector body %-5s widths %-24s calls %s\n", fn, sig[2], sig[3], sig[4], !isnothing(i), widths, isempty(calls) ? "none" : join(calls, " "))
    end
    return nothing
end

# Elementary floating-point operations per point: the instructions of each kernel's optimized
# scalar IR (one point, inlined body) that compute (fadd, fsub, fmul, fdiv, fneg, fma/fmuladd,
# sqrt, fcmp, select; a vector instruction counts once), the functions of `fast_*` inlined.
function kernel_ops()
    InteractiveUtils = Base.require(Base.PkgId(Base.UUID("b77e0a4c-d291-57a0-90e8-8db25a27a240"), "InteractiveUtils"))
    pat = r"= (fadd|fsub|fmul|fdiv|fneg|fcmp|select)\b|@llvm\.(fma|fmuladd|sqrt)\."
    for (fn, sig) in KERNEL_SIGS
        endswith(string(nameof(fn)), "!") && continue
        ir = sprint(io -> InteractiveUtils.code_llvm(io, fn, sig; debuginfo = :none))
        n = count(_ -> true, eachmatch(pat, ir))
        @printf("%-9s %-8s %-7s: %5d operations per point\n", nameof(fn), sig[1], sig[2], n)
    end
    return nothing
end

# StrictModeTest's proof on every timed signature: (:typestable, :noboxing) on the kernels and
# loops, and :noalloc on the loops.
function proof()
    SMT = Base.require(Base.PkgId(Base.UUID("a64655d1-1e86-453c-b761-1219f9f51c2b"), "StrictModeTest"))
    ks = [(f, s) for (f, s) in KERNEL_SIGS if !endswith(string(nameof(f)), "!")]
    ls = [(f, s) for (f, s) in KERNEL_SIGS if endswith(string(nameof(f)), "!")]
    a = Base.invokelatest(SMT.test_signatures, ks; guarantees = (:typestable, :noboxing))
    b = Base.invokelatest(SMT.test_signatures, ls; guarantees = (:typestable, :noboxing, :noalloc))
    fails = filter(x -> x.status === :fail, vcat(a, b))
    foreach(println, fails)
    return (; signatures = length(ks) + length(ls), findings = length(a) + length(b), failing = length(fails))
end

# ---------------------------------------------------------------------------------------------
# Timing: one child per arm per round ("kernel", "libxc", "rustxc"), one thread, arm order
# rotating; the polarized correlation in both forms, and the (A3) form twice (`:a3again`) for the
# band of two timings of one kernel in one child. References in Float64 on the cell's points.
# ---------------------------------------------------------------------------------------------

const TIME_CELLS = [
    (f, spin, form, K, prec) for prec in ("Float64", "Float32") for (f, spin, form) in
        ((:x, :restricted, :plain), (:x, :polarized, :plain), (:c, :restricted, :plain), (:c, :polarized, :a3), (:c, :polarized, :twopass), (:c, :polarized, :a3again))
        for K in 0:2
]
cellkey(f, spin, form, K, prec) = "$f $spin $form $K $prec"
refkey(f, spin, K, prec) = "$f $spin $K $prec"

function time_child(arm, npoints)
    Threads.nthreads() == 1 || error("expected one thread")
    L = arm == "libxc" ? Bench.XCLib(ENV["PUREXC_LIBXC_LIB"]) : arm == "rustxc" ? Bench.XCLib(ENV["PUREXC_RUSTXC_LIB"]) : nothing
    LX = Base.require(Main, :Libxc)
    done = Set{String}()
    for (f, spin, form, K, prec) in TIME_CELLS
        if arm == "kernel"
            T = prec == "Float64" ? Float64 : Float32
            x = cell_inputs(f, spin, prec, npoints)
            o = cell_outputs(T, spin, K, npoints)
            fm = form === :a3again ? :a3 : form
            r = Bench.time_cell(() -> run_cell!(o, f, spin, fm, Val(K), x))
            println("RESULT\t", cellkey(f, spin, form, K, prec), "\t", r[1])
        else
            key = refkey(f, spin, K, prec)
            key in done && continue
            push!(done, key)
            x = map(a -> Float64.(a), cell_inputs(f, spin, prec, npoints))
            o = Bench.libxc_outputs(spin, :mgga, K, npoints; lapl = true)
            run = Bench.reference_run(LX, L, IDS[f], spin === :restricted ? 1 : 2, K, x, o)
            r = Bench.time_cell(run)
            println("RESULT\t", key, "\t", r[1])
        end
        flush(stdout)
    end
    return nothing
end

function time_run(arm, npoints)
    env = Base.active_project()
    cmd = `$(Base.julia_cmd()) -t 1 --heap-size-hint=6G --project=$(dirname(env)) $(@__FILE__) --child $arm $npoints`
    res = Dict{String, Float64}()
    for line in split(withenv(() -> read(cmd, String), "OMP_NUM_THREADS" => "1"), '\n')
        p = split(line, '\t')
        p[1] == "RESULT" && (res[p[2]] = parse(Float64, p[3]))
    end
    return res
end

function time_driver(rounds, npoints, outpath)
    JSON = Base.require(Base.PkgId(Base.UUID("682c06a0-de6a-54ab-a142-c8b1cf79cde6"), "JSON"))
    arms = ("kernel", "libxc", "rustxc")
    t = Dict(a => Dict{String, Vector{Float64}}() for a in arms)
    for r in 1:rounds
        order = circshift(collect(arms), r - 1)
        for a in order, (k, s) in time_run(a, npoints)
            push!(get!(t[a], k, Float64[]), s)
        end
        println("round $r done (", join(order, ","), ")")
        flush(stdout)
    end
    @printf("%-34s %8s %8s %8s | %-15s | %-15s\n", "cell", "ns", "libxc", "rustxc", "vs Libxc med [min, max]", "vs rustxc med [min, max]")
    for (f, spin, form, K, prec) in TIME_CELLS
        k, rk = cellkey(f, spin, form, K, prec), refkey(f, spin, K, prec)
        s, l, ru = t["kernel"][k], t["libxc"][rk], t["rustxc"][rk]
        a, b = l ./ s, ru ./ s
        @printf(
            "%-34s %8.1f %8.1f %8.1f | %6.2f [%6.2f, %6.2f] | %6.2f [%6.2f, %6.2f]\n", k, 1.0e9 * median(s) / npoints,
            1.0e9 * median(l) / npoints, 1.0e9 * median(ru) / npoints, median(a), minimum(a), maximum(a), median(b), minimum(b), maximum(b)
        )
    end
    for K in 0:2, prec in ("Float64", "Float32")
        a3, tp, aa = (t["kernel"][cellkey(:c, :polarized, fm, K, prec)] for fm in (:a3, :twopass, :a3again))
        @printf("m06l_c polarized %d %s: a3/twopass %s; A/A a3/a3again %s\n", K, prec, round.(a3 ./ tp; digits = 3), round.(a3 ./ aa; digits = 3))
    end
    open(io -> JSON.json(io, (; points = npoints, rounds, times = t); pretty = true), outpath, "w")
    return println("wrote ", outpath)
end

median(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)

if abspath(PROGRAM_FILE) == @__FILE__
    if !isempty(ARGS) && ARGS[1] == "--child"
        time_child(ARGS[2], parse(Int, ARGS[3]))
    else
        rounds = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 8
        npoints = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 1_000_000
        out = length(ARGS) >= 3 ? ARGS[3] : "m06_profile.json"
        time_driver(rounds, npoints, out)
    end
end
