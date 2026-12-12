# Reference rows of the specs' "Reference values" tables (Libxc 7.0.0, Float64): the input, zk and
# vrho. Restricted rows give n; polarized rows give (n_α, n_β) and vrho = (vrho_α, vrho_β).
@testmodule LDAReference begin
    using PureXC

    const LDA_X = (
        (1.0e-6, -0.0073855876638202235, -0.009847450218426965),
        (0.01, -0.15911766269205826, -0.212156883589411),
        (1.0, -0.7385587663820223, -0.9847450218426964),
        (100.0, -3.4280861230056243, -4.570781497340832),
        ((0.3, 0.1), -0.575171388289353, (-0.8305661184154147, -0.5758823822969721)),
        ((1.0, 0.001), -0.929689099822912, (-1.2407009817987997, -0.1240700981798798)),
        ((0.02, 0.02), -0.2525835451440944, (-0.33677806019212586, -0.33677806019212586)),
    )
    const LDA_C_PW = (
        (1.0e-6, -0.00477162315902391, -0.0060858858656315734),
        (0.01, -0.03769770328922326, -0.04387606205358233),
        (1.0, -0.07120031359839032, -0.0794572203196884),
        (100.0, -0.1125111809948515, -0.12205070626815523),
        ((0.3, 0.1), -0.05824958052852496, (-0.05385591326647189, -0.10055877615182211)),
        ((1.0, 0.001), -0.03768321214182925, (-0.04168267033646179, -0.2870635770635308)),
        ((0.02, 0.02), -0.04675320448391642, (-0.0536287333531124, -0.0536287333531124)),
    )
    const LDA_C_PW_MOD = (
        (1.0e-6, -0.004771623035336743, -0.006085885635601924),
        (0.01, -0.03769764282445714, -0.04387597615794007),
        (1.0, -0.07120005886619186, -0.07945690779111174),
        (100.0, -0.11251060623211576, -0.12205005230913385),
        ((0.3, 0.1), -0.05824939474999474, (-0.05385574005674182, -0.10055836084415391)),
        ((1.0, 0.001), -0.037683529511408645, (-0.04168306420165874, -0.2870566027090974)),
        ((0.02, 0.02), -0.046753101645079384, (-0.05362859476471246, -0.05362859476471246)),
    )

    const FUNCTIONALS = ((lda_x, LDA_X), (lda_c_pw, LDA_C_PW), (lda_c_pw_mod, LDA_C_PW_MOD))

    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]

    # The relative difference of every entry of `got` from `want`, entry by entry.
    reldiff(got::Real, want::Real) = abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))

    # The specs' grid: n log-spaced over [1e-6, 1e3]; polarized at ζ ∈ {0, 0.25, −0.6, 0.95} with
    # n_α = n(1 + ζ)/2 and n_β = n(1 − ζ)/2 rounded to Float64.
    const GRID_N = exp10.(range(-6, 3; length = 19))
    const GRID_ζ = (0.0, 0.25, -0.6, 0.95)
    const GRID_POLARIZED = [(n * (1 + ζ) / 2, n * (1 - ζ) / 2) for n in GRID_N for ζ in GRID_ζ]

    # The functional `f` with its parameters and thresholds converted exactly to BigFloat, so that
    # it is the same function as `f`. For a Float32 functional this keeps ε_ζ = eps(Float32):
    # `build(BigFloat)` has ε_ζ = eps(Float64), so its ζ-factor rule would replace a factor at
    # other points than `f` does.
    big_thresholds(t) = PureXC.Thresholds{BigFloat}(big(t.density), big(t.sigma), big(t.zeta), big(t.sigma_floor))
    exact_big(f::PureXC.LDAExchange) = PureXC.LDAExchange{BigFloat}(big_thresholds(f.thresholds))
    exact_big(f::PureXC.PW92Correlation) = PureXC.PW92Correlation{BigFloat}(
        map(p -> big.(p), f.params), big(f.fz20), big_thresholds(f.thresholds)
    )
    exact_big(f::PureXC.VWNCorrelation) = PureXC.VWNCorrelation{BigFloat}(
        map(p -> big.(p), f.sets), big(f.fz20), big_thresholds(f.thresholds)
    )
    exact_big(f::PureXC.VWNRPACorrelation) = PureXC.VWNRPACorrelation{BigFloat}(map(p -> big.(p), f.sets), big_thresholds(f.thresholds))
    exact_big(f::PureXC.PZ81Correlation) = PureXC.PZ81Correlation{BigFloat}(big.(f.U), big.(f.P), big_thresholds(f.thresholds))

    # The oracle of the outputs of order K of `g` with result type T: `exact_big(g)`, except for a
    # Float32 call above `_float32_max_order`, which evaluates the default constants in Float64
    # (`PureXC._widened`) and whose oracle is the default functional in BigFloat with the thresholds
    # of g, `PureXC._widened(g, BigFloat)`: the `exact_spec` of PerEntry, which "a Float32 functional
    # widens to its default" checks it equals.
    oracle(g, T, K) = T === Float32 && K > PureXC._float32_max_order(typeof(g)) ? PureXC._widened(g, BigFloat) : exact_big(g)

    # The largest error of the outputs `got`, in the type T, against `want`, in units of eps(T): each
    # output relative to max(its largest entry of magnitude at most floatmax(T), floatmin(T)). An
    # entry whose exact value exceeds floatmax(T) must be the infinity of its sign, and otherwise
    # the error is Inf.
    function error_eps(got, want, T)
        worst = 0.0
        for name in keys(want)
            g, w = [getfield(got, name)...], [getfield(want, name)...]
            fits = abs.(w) .<= floatmax(T)
            all(@. ifelse(fits, isfinite(g), isinf(g) & (sign(g) == sign(w)))) || return Inf
            any(fits) || continue
            scale = max(maximum(abs, w[fits]), big(floatmin(T)))
            worst = max(worst, Float64(maximum(abs.(big.(g[fits]) .- w[fits])) / scale / eps(T)))
        end
        return worst
    end

    # The bound, in eps(T) relative to the largest entry of each output, of the outputs at order K
    # of the functional g at the input x, against `oracle`. The measured values above order 3 are
    # the largest errors that `test/scans/point_bounds.jl` measures over the points of "LDA
    # functionals at orders 0 to 3" and "LDA functionals at orders 4 to 10" (lda_x, lda_c_pw and
    # lda_c_pw_mod), "VWN functionals at orders 0 to 3" and "VWN functionals at orders 4 to 10"
    # (lda_c_vwn and lda_c_vwn_rpa) and "lda_c_pz at orders 0 to 3" and "lda_c_pz at orders 4 to 10",
    # restricted and polarized, Float32 and Float64.
    # 1 ± ζ is formed from the channels (spec lda_c_pw, section 7, rule 3), so near full
    # polarization it adds no conditioning:
    # - Float32 above `_float32_max_order` (PW92, orders 2 to 10; lda_c_vwn and lda_c_vwn_rpa, orders
    #   3 to 10; lda_c_pz, orders 3 to 10), evaluated in Float64 with the default constants and
    #   rounded: 5, bound (c), against `oracle`, measured at most 0.48 (restricted lda_c_pw) and 0.49
    #   (polarized lda_c_vwn_rpa and lda_c_pz).
    # - otherwise, at K ≤ 3, 2100, bound (b) of "LDA functionals agree with BigFloat", and 3400 for
    #   VWN, bound (b) of "VWN functionals agree with BigFloat", and 1200 for lda_c_pz, bound (b) of
    #   "lda_c_pz agrees with BigFloat"; at K ≥ 4, 1000, bound (c), measured
    #   at most 12.5, 15.6, 16.6, 43.5, 43.5, 58.6 and 58.6 at K = 4 to 10 (lda_c_pw_mod at K = 9 and
    #   10), for VWN 29.9, 51.1, 53.2, 53.2, 95.8, 103.1 and 115.2 (lda_c_vwn_rpa at K = 10), and for
    #   lda_c_pz 16.0, 25.2, 30.0, 30.0, 34.7, 46.3 and 50.8 (polarized, at K = 10).
    function point_bound(g, x, T, K)
        T === Float32 && K > PureXC._float32_max_order(typeof(g)) && return 5.0
        K > 3 && return 1000.0
        g isa PureXC.PZ81Correlation && return 1200.0
        return g isa Union{PureXC.VWNCorrelation, PureXC.VWNRPACorrelation} ? 3400.0 : 2100.0
    end

    # Whether rule 3 can decide differently in the type of the input than exactly: the smaller
    # u± = 2n_σ/n_r of the raised channels, formed in that type as `PureXC._zeta_parts` forms it
    # (two roundings) and exactly, lies on different sides of ε_ζ (the tie its docstring states).
    # Such a point is compared with no oracle. Restricted inputs and lda_x never tie.
    zeta_tie(g, x::Real) = false
    function zeta_tie(g, x::Tuple)
        g isa PureXC._ZetaLDA || return false
        t = g.thresholds
        a, b = max(x[1], t.density), max(x[2], t.density)
        u, ue = 2 * min(a, b) / (a + b), 2 * min(big(a), big(b)) / (big(a) + big(b))
        return (u < t.zeta) != (ue < t.zeta)
    end

    # The largest error of the entries of one output, relative to its largest BigFloat entry.
    function scaled_error(got, want)
        scale = maximum(abs, want)
        iszero(scale) && return all(iszero, got) ? 0.0 : Inf
        return Float64(maximum(abs.(big.(got) .- want)) / scale)
    end

    # The points of the orders-0-to-10 items at the orders `Ks`, Float32 and Float64, for the
    # functionals `builds` (lda_x, lda_c_pw and lda_c_pw_mod by default); `test` is called with each
    # error and its bound.
    function order_sweep(Ks, test; builds = (lda_x, lda_c_pw, lda_c_pw_mod))
        for T in (Float32, Float64), K in Ks, build in builds
            g = build(T)
            gb = oracle(g, T, K)
            P = exponent(PureXC._lda_density_max(T, Val(K)))
            for p in unique([0:16:P; 5; P])
                n = ldexp(one(T), p)
                splits = Any[n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4)]
                for x in (T(2.0e-15), T(1.0e-6), one(T))
                    push!(splits, (n, x), (x, n))
                end
                # Near full polarization, where 1 − ζ is near ε_ζ: the ratios that set n_max, below,
                # at and just above ε_ζ/2, and near ε_ζ.
                for r in (T === Float32 ? (5.0e-8, 6.3e-8, 1.0e-7, 2.0e-7) : (1.1e-16, 1.122e-16, 1.15e-16, 2.25e-16))
                    push!(splits, (n / 2, T(r * n / 2)), (T(r * n / 2), n / 2))
                end
                for x in splits
                    zeta_tie(g, x) && continue
                    err = error_eps(xc_derivatives(g, Val(K), x), xc_derivatives(gb, Val(K), map(big, x)), T)
                    test(err, point_bound(g, x, T, K))
                end
            end
        end
        return nothing
    end
end

# Oracle: the specs' Libxc 7.0.0 reference rows. Tolerance (a): 1e-6 relative, the user's floor;
# each spec measured the difference of its equations in BigFloat from these rows at ≤ 9e-15.
@testitem "reference values of the LDA functionals" setup = [LDAReference] begin
    using .LDAReference: FUNCTIONALS, total, reldiff
    for (build, rows) in FUNCTIONALS
        f = build()
        for (ρ, zk, vrho) in rows
            r = xc_derivatives(f, Val(1), ρ)
            @test reldiff(r.e / total(ρ), zk) <= 1.0e-6
            @test reldiff(r.vrho, vrho) <= 1.0e-6
            # Exact: the value is formed by the same operations at every order.
            @test energy_density(f, ρ) == r.e
        end
    end
end

# Oracle: the same functional built for BigFloat (256 bits), on the same Float64 inputs converted
# exactly. Bound (b) c·eps·N, relative to the largest BigFloat entry of the same output. N counts
# the roundings of eps/2 that reach one output coefficient on the longest path, polarized PW92:
# - 73 series operations, each a coefficient that is a sum of at most L = 10 products, so at most
#   20 roundings: ζ and n_r (5: a − b, a + b, the inverse's product, the product, n_r/s), r_s (2),
#   √r_s (1), the three fits (E1) (14 each: 7 for the Horner sum, 2A·q, 1 + α₁r_s, two scalings,
#   the product, and the series parts of the inverse and the log1p counted below), f(ζ) (E3) (9),
#   ζ⁴ and 1 − ζ⁴ (3), the combination (E4) (8), the change of variables, the product with n_r
#   and the scaling of `derivatives` (3), 5 + 2 + 1 + 42 + 9 + 3 + 8 + 3 = 73: 73·20 = 1460;
# - 10 univariate functions (fast_invcbrt, fast_sqrt, three inverses and three fast_log1p in
#   (E1), two fast_cbrt in (E3); the inverse for ζ is in the 73), each K = 3 Horner steps of a
#   series product: 10·3·20 = 600;
# - the scalar kernels of those 10 functions, within 2 ulps = 4 roundings each: 40.
# N = 1460 + 600 + 40 = 2100. c = 1: eps/2 per rounding, doubled for the propagation of an error
# through the later operations to first order. lda_x takes the same bound, which covers its 5 operations widely.
# Largest measured: 44·eps relative to the largest entry (lda_c_pw, v3rho3, polarized); entry by
# entry, each against itself, 1385·eps.
@testitem "LDA functionals agree with BigFloat" setup = [LDAReference] begin
    using .LDAReference: FUNCTIONALS, GRID_N, GRID_POLARIZED, scaled_error
    tol = 2100 * eps(Float64)
    worst = Ref(0.0)
    for (build, _) in FUNCTIONALS
        f, fbig = build(), build(BigFloat)
        for ρ in Iterators.flatten((GRID_N, GRID_POLARIZED))
            got = xc_derivatives(f, Val(3), ρ)
            want = xc_derivatives(fbig, Val(3), map(big, ρ))
            @test keys(got) == keys(want)
            for name in keys(want)
                err = scaled_error(getfield(got, name), getfield(want, name))
                worst[] = max(worst[], err)
                @test err <= tol
            end
        end
    end
    @test 0 < worst[] <= tol
end

# Spec lda_c_pw, section 5: f''(0) = 1.709921 as printed in [PW92]. Spec lda_c_pw_mod, section 5:
# the exact value 4/(9(2^(1/3) − 1)), which is 1.7099209341613657 in Float64.
@testitem "PW92 constants" begin
    @test lda_c_pw().fz20 == 1.709921
    @test lda_c_pw(Float32).fz20 == 1.709921f0
    # In BigFloat the decimal itself. Called through runtime dispatch: a call compiled into this
    # item folds the method into its caller, and its line records no count.
    @test lda_c_pw(BigFloat).fz20 == Base.invokelatest(PureXC._pw92_fz20, BigFloat) == big"1.709921"
    @test lda_c_pw_mod().fz20 == 1.7099209341613657
    @test lda_c_pw_mod(Float32).fz20 == Float32(4 / (9 * (cbrt(big(2)) - 1)))
    @test lda_c_pw_mod(BigFloat).fz20 == 4 / (9 * (cbrt(big(2)) - 1))
    @test lda_c_pw().params == (
        (0.031091, 0.2137, 7.5957, 3.5876, 1.6382, 0.49294),
        (0.015545, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517),
        (0.016887, 0.11125, 10.357, 3.6231, 0.88026, 0.49671),
    )
    @test map(p -> p[1], lda_c_pw_mod().params) == (0.0310907, 0.01554535, 0.0168869)
    @test map(p -> p[2:end], lda_c_pw_mod().params) == map(p -> p[2:end], lda_c_pw().params)
    for build in (lda_x, lda_c_pw, lda_c_pw_mod)
        t = build().thresholds
        @test t.density == 1.0e-15
        @test t.zeta == 2.220446049250313e-16
        @test build(Float32).thresholds.zeta == eps(Float32)
    end
    @test kind(lda_x()) == :exchange
    @test kind(lda_c_pw()) == :correlation
    @test family(lda_c_pw_mod()) == :lda
end

# Spec section 7, "Libxc behavior", rule 1: the total density below n_thr is cut off (strict).
@testitem "LDA cut-off at the density threshold" begin
    for f in (lda_x(), lda_c_pw(), lda_c_pw_mod())
        for ρ in (0.999e-15, (0.999e-15, 0.0), (0.4995e-15, 0.4995e-15))
            r = xc_derivatives(f, Val(3), ρ)
            @test all(x -> all(iszero, x), values(r))
        end
    end
    # n = 1.0e-15 is not cut off. Oracle: the spec's printed zk, 5 and 8 significant digits.
    # Tolerance (a): half a unit in the last printed digit, relative.
    @test abs(xc_derivatives(lda_c_pw(), Val(0), 1.0e-15).e / 1.0e-15 + 6.896e-6) <= 0.5e-9
    @test abs(xc_derivatives(lda_c_pw_mod(), Val(0), 1.0e-15).e / 1.0e-15 + 6.8960262e-6) <= 0.5e-13
    # Polarized, the test is on n_α + n_β.
    for f in (lda_c_pw(), lda_c_pw_mod())
        @test xc_derivatives(f, Val(0), (1.0e-15, 0.0)).e < 0
    end
end

# Oracle: x₀^(4/3), (4/3)·x₀^(1/3) and (2/9)·x₀^(-2/3) in 256-bit BigFloat at the rounded point x₀,
# the coefficients of the series of order 1 (polarized channels) and 2 (restricted density) that
# lda_x forms without a division. Points: the density threshold and 2000 log-uniform densities from
# it to 1e230 (Float64) and 1e28 (Float32), the LDA domain. Bound, in units of eps(T) of each
# reference: 2.5 for the value and the order-1 coefficient, 5 for the order-2 coefficient. Largest
# measured over 3·10⁴ log-uniform points per type over these ranges and 10⁵ over [1e-10, 1e10]
# (Float64) and [1e-5, 1e5] (Float32): 1.91 (value), 2.24 (order 1) and 4.45 (order 2).
@testitem "lda_x's division-free n^(4/3) series against BigFloat" begin
    using Random
    using PureTaylor: variable
    ref(x, k) = setprecision(BigFloat, 256) do
        p = big(4) / 3
        return prod((p - (j - 1)) / j for j in 1:k; init = big(1)) * big(x)^(p - k)
    end
    hi(::Type{Float64}) = 230
    hi(::Type{Float32}) = 28
    for T in (Float32, Float64), K in (1, 2)
        rng = Xoshiro(20261212)
        xs = [T(1.0e-15); [T(exp10(-15 + (hi(T) + 15) * rand(rng))) for _ in 1:2000]]
        for x0 in xs
            got = PureXC._lda_x_pow43(variable(Val(1), Val(K), Val(1), x0), Val(K))
            for k in 0:K
                r = ref(x0, k)
                @test abs(big(got.c[k + 1]) - r) <= (k == 2 ? 5 : 2.5) * eps(T(r))
            end
        end
    end
end

# Spec lda_x, section 7: a channel with n_σ ≤ n_thr contributes zero (rule 2), so the restricted
# energy is zero for n ≤ 2 n_thr (rule 3).
@testitem "lda_x per-channel rule" begin
    f = lda_x()
    for n in (1.0, 1.001, 1.999, 2.0) .* 1.0e-15
        @test all(iszero, values(xc_derivatives(f, Val(3), n)))
    end
    # Oracle: the spec's zk = −9.3068e-6 at n = 2.001e-15. Tolerance (a): half a unit in the last
    # printed digit.
    @test abs(xc_derivatives(f, Val(0), 2.001e-15).e / 2.001e-15 + 9.3068e-6) <= 0.5e-10
    @test all(x -> all(iszero, x), values(xc_derivatives(f, Val(3), (0.9995e-15, 0.9995e-15))))
    @test xc_derivatives(f, Val(0), (1.0005e-15, 1.0005e-15)).e < 0
    # The β channel contributes an exact zero to every output at n_β ≤ n_thr.
    ref = xc_derivatives(f, Val(3), (0.01, 0.0))
    for ρβ in (0.0, 0.5e-15, 1.0e-15)
        r = xc_derivatives(f, Val(3), (0.01, ρβ))
        # Oracle: the spec's zk. Tolerance (a): 1e-6 relative, the user's floor.
        @test abs(r.e / 0.01 + 0.20047569263577633) <= 1.0e-6 * 0.20047569263577633
        @test iszero(r.vrho[2])
        @test iszero(r.v2rho2[2]) && iszero(r.v2rho2[3])
        @test all(iszero, r.v3rho3[2:4])
        # Oracle: the result at n_β = 0. Exact: each channel is seeded at its own scale, n_α and
        # n_thr at all three points, so the α channel is the same computation and the β channel
        # contributes exact zeros.
        @test r == ref
    end
    # Oracle: the spec's vrho_β = −1.42e-5 at n_β = 1.5e-15. Tolerance (a): half a unit in the
    # last printed digit.
    @test abs(xc_derivatives(f, Val(1), (0.01, 1.5e-15)).vrho[2] + 1.42e-5) <= 0.5e-7
end

# Spec lda_c_pw and lda_c_pw_mod, section 7, rule 2: each channel is raised to n_thr before r_s and
# ζ are formed, and the derivative with respect to a raised channel is the one at n_thr.
@testitem "PW92 channels raised to the density threshold" setup = [PerEntry] begin
    # The derivatives at different raw inputs are exact: the raised densities are the same, and both
    # are seeded by the raised channels (`_seed_scales`), so every series is the same computation.
    # Oracle: the spec's values. Tolerance (a): 1e-6 relative, the user's floor. v2rho2_ββ: oracle
    # `exact_spec`, tolerance (a) 1e-6, not Libxc: Libxc forms 1 − ζ from the rounded ζ, and the
    # spec's Libxc value 1.740992732755484e9 is 5.33e-4 relative from the exact one (measured).
    for (f, zk, vβ, v2ββ) in (
            (lda_c_pw(), -0.020296494557675415, -0.15101284284991515, 1.740992732755484e9),
            (lda_c_pw_mod(), -0.020296576673299066, -0.15101107190123725, nothing),
        )
        ref = xc_derivatives(f, Val(2), (0.01, 0.0))
        exact_ββ = PerEntry.exact_entry(f, Val(2), ((0.01, 0.0),), :v2rho2, 3)
        isnothing(v2ββ) || @test isapprox(abs(v2ββ - exact_ββ) / exact_ββ, 5.33e-4; rtol = 0.01)
        for ρβ in (0.0, 0.5e-15, 1.0e-15)
            n = 0.01 + ρβ
            r = xc_derivatives(f, Val(2), (0.01, ρβ))
            @test abs(r.e / n - zk) <= 1.0e-6 * abs(zk)
            @test abs(r.vrho[2] - vβ) <= 1.0e-6 * abs(vβ)
            @test abs(r.v2rho2[3] - exact_ββ) <= 1.0e-6 * abs(exact_ββ)
            # e = n·ε_c with the caller's n and the same ε_c. Bound (b): e/n carries one rounding
            # of the product and one of the quotient on each side, 4 roundings of eps/2.
            @test abs(r.e / n - ref.e / 0.01) <= 2 * eps() * abs(zk)
            for name in keys(ref)[2:end]
                @test getfield(r, name) == getfield(ref, name)
            end
        end
    end
    # Both channels raised to n_thr. Oracle: the spec's lda_c_pw values. Tolerance (a): 1e-6.
    for (f, zk, v) in ((lda_c_pw(), -8.674368563248956e-6, -1.1544342326421484e-5), (lda_c_pw_mod(), nothing, nothing))
        ref = xc_derivatives(f, Val(2), (1.0e-15, 1.0e-15))
        for x in (0.5005e-15, 0.9995e-15, 1.0e-15)
            r = xc_derivatives(f, Val(2), (x, x))
            if !isnothing(zk)
                @test abs(r.e / 2x - zk) <= 1.0e-6 * abs(zk)
                @test all(abs.(r.vrho .- v) .<= 1.0e-6 * abs(v))
            end
            # e is the caller's n times the same ε_c; bound (b) as above.
            @test abs(r.e / 2x - ref.e / 2.0e-15) <= 2 * eps() * abs(ref.e / 2.0e-15)
            for name in keys(ref)[2:end]
                @test getfield(r, name) == getfield(ref, name)
            end
        end
    end
end

# Spec lda_c_pw, section 7, rule 3: a factor (1 ± ζ)^(4/3) with u± < ε_ζ, u₊ = 2n_α/n_r and
# u₋ = 2n_β/n_r of the raised channels, is the constant ε_ζ^(4/3), which has no derivative. At
# n_α = 1000 and n_β = 1e-14 the factor is replaced, so v2rho2_ββ is small (Libxc 2.6e-3); at
# n_β = 1.2e-13 it is kept and v2rho2_ββ is large. Only the qualitative effect is checked, as in
# the spec.
@testitem "PW92 ζ-factor replacement" begin
    for f in (lda_c_pw(), lda_c_pw_mod())
        small = xc_derivatives(f, Val(2), (1000.0, 1.0e-14)).v2rho2[3]
        large = xc_derivatives(f, Val(2), (1000.0, 1.2e-13)).v2rho2[3]
        @test isfinite(small) && abs(small) < 1
        @test large > 1.0e6
    end
end

# Rule 3 is decided on u₋ = 2n_β/n_r, not on the rounded 1 − ζ. At n_α = 1000 the
# rounded 1 − ζ, ζ = (n_α − n_β)/n, is ε_ζ at n_β = 1e-13, 1.1e-13 and 1.2e-13, while u₋ is below
# ε_ζ at the first two (factor replaced, v2rho2_ββ small) and above it at the third (kept, large);
# exact: the u₋ values of the spec, formed by the same two roundings. Each u₋ is at least 1% from
# ε_ζ, far from the few ulps within which the rounded u₋ and the exact one can fall on different
# sides. Every entry at orders 0 to 3 is finite and within the per-entry bound (`entries_ok`,
# 1e-6 relative, the user's floor) of `exact_spec`, which applies the same rule in BigFloat.
@testitem "PW92 ζ-factor decided on the channels" setup = [PerEntry] begin
    using PureTaylor: variable, derivatives
    using .PerEntry: entries_ok
    for f in (lda_c_pw(), lda_c_pw_mod())
        a = 1000.0
        ε = f.thresholds.zeta
        for (b, u) in ((1.0e-13, 1.9999999999999997e-16), (1.1e-13, 2.1999999999999998e-16), (1.2e-13, 2.3999999999999996e-16))
            @test 1 - (a - b) / (a + b) == ε
            @test 2 * b / (a + b) == u
        end
        @test 2.1999999999999998e-16 < ε < 2.3999999999999996e-16
        small = xc_derivatives(f, Val(2), (a, 1.1e-13)).v2rho2[3]
        @test isfinite(small) && abs(small) < 1
        @test xc_derivatives(f, Val(2), (a, 1.2e-13)).v2rho2[3] > 1.0e6
        for b in (1.1e-13, 1.2e-13), K in 0:3
            r = xc_derivatives(f, Val(K), (a, b))
            @test all(x -> all(isfinite, x), values(r))
            @test entries_ok(f, Val(K), (a, b); got = r)
        end
    end
    # The factor (1 + x)^(4/3) of f(ζ) alone: its series is kept at 1 + x = ε_ζ and replaced by a
    # constant below (rule 3, strict). Exact: a zero derivative.
    ε = lda_c_pw().thresholds.zeta
    kept = PureXC._zeta_pow43(variable(Val(1), Val(1), Val(1), ε), ε)
    gone = PureXC._zeta_pow43(variable(Val(1), Val(1), Val(1), prevfloat(ε)), ε)
    @test !iszero(derivatives(kept, (1.0,))[2])
    @test iszero(derivatives(gone, (1.0,))[2])
end

# Review focus 1: a fully polarized point gives finite values at every order, equal to the rule's
# floor behavior.
@testitem "fully polarized LDA points" begin
    for f in (lda_x(), lda_c_pw(), lda_c_pw_mod()), K in 0:4, ρ in ((0.3, 0.0), (0.0, 0.3), (1.0e-6, 0.0))
        r = xc_derivatives(f, Val(K), ρ)
        @test all(x -> all(isfinite, x), values(r))
        # Oracle: the channel at n_thr. The derivatives are exact: they are those at the same raised
        # densities with the same seed scales. Bound (b) for the energy e = n·ε_c, which uses the
        # caller's n: it changes by n_thr/n ≤ 1e-9, plus two roundings.
        floor = map(x -> iszero(x) ? 1.0e-15 : x, ρ)
        w = xc_derivatives(f, Val(K), floor)
        @test abs(r.e - w.e) <= (1.0e-9 + 2 * eps()) * abs(w.e)
        for name in keys(r)[2:end]
            @test getfield(r, name) == getfield(w, name)
        end
    end
end

# Review focus 2: ρ = 0 and ρ = −0.0 give exact zeros at every order.
@testitem "zero densities give exact zeros" begin
    for f in (lda_x(), lda_c_pw(), lda_c_pw_mod(), lda_x(Float32), lda_c_pw(Float32), lda_c_pw_mod(Float32)), K in 0:4
        for ρ in (0.0, -0.0, (0.0, 0.0), (-0.0, 0.0), (-0.0, -0.0), (0.0f0, -0.0f0))
            r = xc_derivatives(f, Val(K), ρ)
            @test all(x -> all(iszero, x), values(r))
        end
    end
end

@testitem "LDA result types" begin
    for build in (lda_x, lda_c_pw, lda_c_pw_mod)
        r = @inferred xc_derivatives(build(Float32), Val(3), (0.3f0, 0.1f0))
        @test all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end]) && r.e isa Float32
        @test (@inferred xc_derivatives(build(Float32), Val(2), 0.3f0)).v2rho2 isa Float32
        @test (@inferred xc_derivatives(build(), Val(2), 0.3f0)).v2rho2 isa Float64
        @test (@inferred xc_derivatives(build(Float32), Val(1), (0.3, 0.1))).vrho isa NTuple{2, Float64}
    end
end

@testitem "LDA functionals allocate nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64), build in (lda_x, lda_c_pw, lda_c_pw_mod)
        f = build(T)
        ρ, ρp = T(0.3), (T(0.3), T(0.1))
        xc_derivatives(f, Val(2), ρ)
        xc_derivatives(f, Val(2), ρp)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp)) isa NamedTuple
    end
    # Float32 at the last order evaluated in Float32, `_float32_max_order`, and the first evaluated
    # in Float64.
    for build in (lda_x, lda_c_pw, lda_c_pw_mod), ρ in (0.3f0, (0.3f0, 0.1f0))
        f = build(Float32)
        k32 = PureXC._float32_max_order(typeof(f))
        @test k32 == (build === lda_x ? 10 : 1)
        for K in (k32, k32 + 1)
            xc_derivatives(f, Val(K), ρ)
            @test (@test_noalloc xc_derivatives(f, Val(K), ρ)) isa NamedTuple
        end
    end
end

# _pw92_eps promotes the value types of r_s and ζ, so a plain ζ, 1 + ζ and 1 − ζ of another type are
# accepted.
@testitem "_pw92_eps with a plain ζ" begin
    using PureTaylor
    pw = lda_c_pw()
    rs = variable(Val(1), Val(2), Val(1), 2.0)
    # Exact: ζ = 0 and ζ = 0.0 give the same operations on the same values.
    @test PureXC._pw92_eps(pw, rs, 0, 1, 1) == PureXC._pw92_eps(pw, rs, 0.0, 1.0, 1.0)
    @test PureXC._pw92_eps(pw, 2.0, 0, 1, 1) == PureXC._pw92_eps(pw, 2.0, 0.0, 1.0, 1.0)
    @test PureXC._pw92_eps(pw, 2.0f0, 0.25, 1.25, 0.75) isa Float64
end

# A `PW92Correlation` has one number type for its parameters and its thresholds, so a Taylor
# parameter makes the thresholds Taylor numbers too. Restricted, the plain density promotes to the
# Taylor type, and the energy carries its derivative with respect to the parameter, checked against
# a 256-bit central difference. Polarized, raising a plain density pair to such a threshold has no
# method (see #8); the item pins that refusal and its message.
@testitem "PW92 with a Taylor parameter" begin
    using PureTaylor
    f0 = lda_c_pw()
    A = variable(Val(1), Val(1), Val(1), f0.params[1][1])
    S = typeof(A)
    series(x) = S((x, zero(x)))
    params = map(p -> map(series, p), f0.params)
    params = (Base.setindex(params[1], A, 1), params[2], params[3])
    t = f0.thresholds
    pw = PureXC.PW92Correlation{S}(params, series(f0.fz20), PureXC.Thresholds{S}(map(series, (t.density, t.sigma, t.zeta, t.sigma_floor))...))
    e = energy_density(pw, 0.3)
    @test e isa S
    @test e.c[1] == energy_density(f0, 0.3)
    d = setprecision(BigFloat, 256) do
        big_pw(a) = PureXC.PW92Correlation{BigFloat}(
            map(p -> map(BigFloat, p), (Base.setindex(f0.params[1], a, 1), f0.params[2], f0.params[3])),
            BigFloat(f0.fz20), PureXC.Thresholds{BigFloat}(map(BigFloat, (t.density, t.sigma, t.zeta, t.sigma_floor))...),
        )
        a, h = BigFloat(f0.params[1][1]), big"1e-30"
        (energy_density(big_pw(a + h), BigFloat(0.3)) - energy_density(big_pw(a - h), BigFloat(0.3))) / 2h
    end
    @test isapprox(e.c[2], d; rtol = 4 * eps(Float64))
    @test_throws MethodError energy_density(pw, (0.2, 0.1))
    @test_throws r"no method matching _raise\(::Tuple\{Float64, Float64\}, ::(PureTaylor\.)?Taylor\{" energy_density(pw, (0.2, 0.1))
end

# The domain limit n_max of an LDA. Oracle: the same functional in BigFloat. Bound (b) of "LDA
# functionals agree with BigFloat", which covers K ≤ 3: 2100·eps(T) relative to the largest entry of
# each output, with floatmin(T) as the smallest scale, so that an output whose exact entries all
# underflow may be zero. Orders 4 to 10 at n_max are checked by "LDA functionals at orders 4 to 10".
@testitem "LDA functionals at the domain limit" begin
    function within(f, fbig, K, ρ, T)
        r = xc_derivatives(f, Val(K), ρ)
        b = xc_derivatives(fbig, Val(K), map(big, ρ))
        return all(keys(r)) do name
            g, w = getfield(r, name), getfield(b, name)
            all(isfinite, g) && maximum(abs.(big.(g) .- w)) <= 2100 * eps(T) * max(maximum(abs, w), big(floatmin(T)))
        end
    end
    # Exact: the measured limits, powers of two.
    measured = Dict(Float64 => (767, 767, 767, 767, 767, 767, 767, 731, 679, 627, 575), Float32 => ntuple(_ -> 95, 11))
    for T in (Float32, Float64), K in 0:10
        n = PureXC._lda_density_max(T, Val(K))
        @test n == ldexp(one(T), measured[T][K + 1])
        for build in (lda_x, lda_c_pw, lda_c_pw_mod)
            f, fbig = build(T), build(BigFloat)
            for ρ in (n, (n, zero(T)), (zero(T), n), (n / 2, n / 2), (n / 4 * 3, n / 4))
                K <= 3 && @test within(f, fbig, K, ρ, T)
            end
            for ρ in (2n, nextfloat(n), (nextfloat(n), zero(T)), (zero(T), nextfloat(n)), (n / 2, n), (floatmax(T), floatmax(T)), (floatmax(T), zero(T)), (zero(T), floatmax(T)))
                @test_throws ArgumentError xc_derivatives(f, Val(K), ρ)
                @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ)
            end
        end
    end
    # The limit is that of the type the functional evaluates in.
    @test_throws "xc: " xc_derivatives(lda_x(Float32), Val(1), 2.0f0^96)
    @test isfinite(xc_derivatives(lda_x(Float32), Val(1), 2.0^96).e)
    @test isfinite(xc_derivatives(lda_x(), Val(1), 2.0f0^96).e)
    @test_throws "xc: " energy_density(lda_x(), 2.0^768)
    @test isfinite(energy_density(lda_x(), 2.0^767))
end

# The seed scales: lda_x seeds each channel at its own value, PW92 the larger raised channel at the
# raised total n_r and the smaller at max(min(2n_σ, n_r), ε_ζ·n_r, m). Exact: each scale is a
# maximum, a minimum, a sum or a product by 2 or ε_ζ of the given numbers.
@testitem "seed scales of the LDA functionals" begin
    @test PureXC._seed_scales(lda_x(), Val(2), (0.25, 0.0)) == (0.25, 1.0e-15)
    @test PureXC._seed_scales(lda_x(Float32), Val(4), (1.0f0, 0.0f0)) == (1.0f0, 1.0f-15)
    # The scales do not depend on the order.
    @test PureXC._seed_scales(lda_x(), Val(12), (0.25, 0.0)) == (0.25, 1.0e-15)
    @test PureXC._seed_scales(lda_x(), Val(3), 0.0) == (1.0e-15,)
    for f in (lda_c_pw(), lda_c_pw_mod())
        @test PureXC._seed_scales(f, Val(2), (0.25, 0.0)) == (0.25 + 1.0e-15, 2.0e-15)
        @test PureXC._seed_scales(f, Val(2), (0.0, 0.25)) == (2.0e-15, 0.25 + 1.0e-15)
        @test PureXC._seed_scales(f, Val(2), (2.0e-15, 0.5e-15)) == (2.0e-15 + 1.0e-15, 2.0e-15)
        @test PureXC._seed_scales(f, Val(2), (0.3, 0.3)) == (0.6, 0.6)
        # Below ε_ζ the smaller channel is seeded at ε_ζ·n_r.
        @test PureXC._seed_scales(f, Val(2), (1.0e5, 0.0)) == (1.0e5 + 1.0e-15, (1.0e5 + 1.0e-15) * f.thresholds.zeta)
        @test PureXC._seed_scales(f, Val(1), 0.5) == (0.5,)
    end
    @test PureXC._seed_scales(lda_c_pw(Float32), Val(4), (0.0f0, -0.0f0)) == (1.0f-15 + 1.0f-15, 1.0f-15 + 1.0f-15)
end

# A nearly empty channel next to a large one: (2^p, ρβ) and (ρβ, 2^p) for 2^p up to n_max, at
# orders 1 to 3 (higher orders are in "LDA functionals at orders 4 to 10"). Oracle: the same
# functional in BigFloat, with its parameters and thresholds converted exactly (`exact_big`; it
# keeps the Float32 ε_ζ), or above `_float32_max_order` in Float32 the default functional (`oracle`).
# Bounds: `point_bound`, with an infinity required exactly where the BigFloat entry exceeds
# floatmax(T). Measured where nothing is ill-conditioned: at most 3.5 (lda_x) and 11 (PW92).
@testitem "LDA functionals at uneven splits" setup = [LDAReference] begin
    using .LDAReference: exact_big, error_eps, oracle, point_bound, zeta_tie
    # Float32 lda_x: the series of the empty channel stays within range. Measured: 1.2 at both
    # points; the order-4 point takes bound (c), 100.
    f = lda_x(Float32)
    fb = exact_big(f)
    ρ = (2.0f0, 2.0f-15)
    @test error_eps(xc_derivatives(f, Val(3), ρ), xc_derivatives(fb, Val(3), big.(ρ)), Float32) <= 2100
    ρ = (1.0f0, 2.0f-15)
    r, b = xc_derivatives(f, Val(4), ρ), xc_derivatives(fb, Val(4), big.(ρ))
    # Exact: v4rho4_ββββ ≈ −7.2e38 is below −floatmax(Float32).
    @test b.v4rho4[5] < -floatmax(Float32) && r.v4rho4[5] == -Inf32
    @test error_eps(r, b, Float32) <= 100
    for T in (Float32, Float64), K in 1:3, build in (lda_x, lda_c_pw, lda_c_pw_mod)
        g = build(T)
        gb = oracle(g, T, K)
        P = exponent(PureXC._lda_density_max(T, Val(K)))
        for p in unique([0:8:P; 5; P]), ρβ in (2.0e-15, 1.0e-6, 1.0), flip in (false, true)
            x = (ldexp(one(T), p), T(ρβ))
            x = flip ? reverse(x) : x
            zeta_tie(g, x) && continue
            err = error_eps(xc_derivatives(g, Val(K), x), xc_derivatives(gb, Val(K), big.(x)), T)
            @test err <= point_bound(g, x, T, K)
        end
    end
end

# Float32 at order 6. lda_x at (1, 2e-15), evaluated in Float32: the β channel is seeded at its own
# value, its series coefficient of order 6 is representable, and the output −1.8e69 is beyond
# floatmax, so it is −Inf. PW92 at (2^23, 1), evaluated in Float64 (order 6 is above its Float32
# order 2): the coefficient of order 6 is 6.2e36, 720 times which exceeds floatmax(Float32), and the
# output is 0.0128. Oracle: `oracle`. Bound (c), in eps(Float32) relative to the largest entry of
# each output: 100 for lda_x (measured 1.9) and 30 for PW92 (measured 0.38).
@testitem "Float32 LDA derivatives at order 6" setup = [LDAReference] begin
    using .LDAReference: exact_big, error_eps, oracle
    f = lda_x(Float32)
    r = xc_derivatives(f, Val(6), (1.0f0, 2.0f-15))
    b = xc_derivatives(exact_big(f), Val(6), (big(1.0f0), big(2.0f-15)))
    # Exact: the entry is beyond floatmax(Float32), so it must be −Inf.
    @test b.v6rho6[7] < -floatmax(Float32) && r.v6rho6[7] == -Inf32
    @test error_eps(r, b, Float32) <= 100
    for build in (lda_c_pw, lda_c_pw_mod)
        g = build(Float32)
        ρ = (2.0f0^23, 1.0f0)
        @test error_eps(xc_derivatives(g, Val(6), ρ), xc_derivatives(oracle(g, Float32, 6), Val(6), big.(ρ)), Float32) <= 30
    end
end

# Orders 0 to 10 at the n_max splits, the uneven splits and (n/2, r·n/2) and its mirror for four
# ratios r near ε_ζ/2 and ε_ζ, for 2^p ≤ n_max with p ∈ 0:16:P, p = 5 and p = P. A Float32 call evaluates in Float64
# above `_float32_max_order` and rounds each output. Oracle:
# `oracle`. Bounds: `point_bound`, with an infinity of the right sign required exactly where the
# BigFloat entry exceeds floatmax(T), so that no NaN passes.
@testitem "LDA functionals at orders 0 to 3" setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(0:3, (e, b) -> @test e <= b)
end

# Orders 4 to 10 of the sweep above. Runs only with PUREXC_SWEEP=1.
@testitem "LDA functionals at orders 4 to 10" tags = [:sweep] setup = [LDAReference] begin
    using .LDAReference: order_sweep
    order_sweep(4:10, (e, b) -> @test e <= b)
end

# Float32 at orders 8 and 9. lda_x at (1, 2e-15), K = 8, evaluated in Float32: the ββ entries of
# orders 6 to 8 are −1.8e69, 4.1e84 and −1.2e100, beyond floatmax(Float32). lda_c_pw at (1, 1e-6),
# K = 9, evaluated in Float64: the order-9 entries range from 19.8 to −1.4e48. Oracle as in "LDA
# functionals at orders 4 to 10". Bound (c), in eps(Float32): 100 for lda_x (measured 1.9) and 30
# for lda_c_pw (measured 0.39, and 0.32 for the entry 19.8 on its own).
@testitem "Float32 LDA derivatives at orders 8 and 9" setup = [LDAReference] begin
    using .LDAReference: exact_big, error_eps, oracle
    f = lda_x(Float32)
    r = @inferred xc_derivatives(f, Val(8), (1.0f0, 2.0f-15))
    b = xc_derivatives(exact_big(f), Val(8), (big(1.0f0), big(2.0f-15)))
    # Exact: infinities where the exact entries exceed floatmax(Float32).
    @test (r.v6rho6[7], r.v7rho7[8], r.v8rho8[9]) == (-Inf32, Inf32, -Inf32)
    @test b.v8rho8[9] < -floatmax(Float32)
    @test error_eps(r, b, Float32) <= 100
    g = lda_c_pw(Float32)
    ρ = (1.0f0, 1.0f-6)
    r = @inferred xc_derivatives(g, Val(9), ρ)
    b = xc_derivatives(oracle(g, Float32, 9), Val(9), big.(ρ))
    @test all(x -> !any(isnan, x), values(r))
    @test r.v9rho9[end] == -Inf32 && b.v9rho9[end] < -floatmax(Float32)
    @test isfinite(r.v9rho9[1]) && abs(r.v9rho9[1] - b.v9rho9[1]) <= 30 * eps(Float32) * abs(b.v9rho9[1])
    @test error_eps(r, b, Float32) <= 30
end

# BigFloat at order 12: 256 bits against 512 bits. Bounds (c) in eps of 256 bits, relative to the
# largest entry of each output: lda_x, 500; PW92, 200. The item asserts its own largest errors,
# measured, per group: lda_x, PW92 restricted and PW92 polarized.
# Runs only with PUREXC_SWEEP=1.
@testitem "BigFloat LDA derivatives at order 12" tags = [:sweep] begin
    worst = Dict(:lda_x => 0.0, :restricted => 0.0, :polarized => 0.0)
    for build in (lda_x, lda_c_pw, lda_c_pw_mod), ρ in (1.0, (1.0, 2.0e-15), (1.0, 1.0e-6), (0.3, 0.1), (1.0e-6, 0.0))
        lo = setprecision(() -> xc_derivatives(build(BigFloat), Val(12), map(big, ρ)), BigFloat, 256)
        hi = setprecision(() -> xc_derivatives(build(BigFloat), Val(12), map(big, ρ)), BigFloat, 512)
        tol = build === lda_x ? 500.0 : 200.0
        group = build === lda_x ? :lda_x : ρ isa Tuple ? :polarized : :restricted
        for name in keys(hi)
            g, w = [getfield(lo, name)...], [getfield(hi, name)...]
            @test all(isfinite, g)
            err = Float64(maximum(abs.(g .- w)) / (eps(BigFloat(1; precision = 256)) * maximum(abs, w)))
            worst[group] = max(worst[group], err)
            @test err <= tol
        end
    end
    # Measured: lda_x 5.35, PW92 restricted 83.1, PW92 polarized 14.2.
    @test worst[:lda_x] <= 5.35
    @test worst[:restricted] <= 83.1
    @test worst[:polarized] <= 14.2
end

# A Float32 call above `_float32_max_order` widens the functional with `_widened`, which converts a
# functional that is not a default with `_with_number_type`, so every concrete functional of the
# package needs a method.
@testitem "every functional converts its number type" begin
    using InteractiveUtils: subtypes
    concrete(T) = isabstracttype(T) ? reduce(vcat, map(concrete, subtypes(T)); init = Any[]) : Any[T]
    types = filter(T -> parentmodule(T) === PureXC, concrete(PureXC.AbstractFunctional))
    @test !isempty(types)
    for T in types
        @test hasmethod(PureXC._with_number_type, Tuple{T, Type{Float64}})
    end
end

# The order above which a Float32 call evaluates in Float64, per functional: 10 for lda_x, 1 for
# PW92 (see `_float32_max_order`). Other types are never widened.
@testitem "Float32 evaluation order of the LDA functionals" begin
    E = PureXC._evaluation_type
    @test (E(lda_x(Float32), Float32, Val(10)), E(lda_x(Float32), Float32, Val(11))) === (Float32, Float64)
    for build in (lda_c_pw, lda_c_pw_mod)
        @test (E(build(Float32), Float32, Val(1)), E(build(Float32), Float32, Val(2))) === (Float32, Float64)
    end
    @test E(lda_c_pw(), Float64, Val(12)) === Float64
    @test E(lda_c_pw(Float32), Float64, Val(3)) === Float64
    @test PureXC._float32_max_order(PureXC.AbstractFunctional) == 2
end

# Per-entry accuracy at the reproducer points of each output entry that is off against its own
# exact value. Oracle: `exact_spec` (PerEntry), the default functional in 512-bit BigFloat, with
# its 1024-bit evaluation as the check on its own precision. Bound: `entries_ok`, 1e-6 relative in
# Float64, the accuracy floor the user set; `float32_bound` in Float32, (b). Each independently computed
# exact value is compared with `exact_spec` within its printed digits, (a) (`agrees`). A
# `@test_broken` names the cause of its failure.
@testitem "lda_x: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, agrees, control_inputs
    f = lda_x(Float32)
    # Rounding growth with the derivative order in Float32, to order 10 (`_float32_max_order`):
    # within `float32_bound`.
    for K in 5:10
        @test entries_ok(f, Val(K), 1.4470649f-8)
        @test entries_ok(f, Val(K), (114.82279f0, 0.00011482279f0))
    end
    @test agrees(-1.369587e37, exact_entry(f, Val(6), (1.4470649f-8,), :v6rho6), 7)
    @test agrees(3.4263817954e14, exact_entry(f, Val(5), ((114.82279f0, 0.00011482279f0),), :v5rho5, 6), 11)
    for T in (Float64, Float32), x in control_inputs(lda_x(T), T)
        @test entries_ok(lda_x(T), Val(3), x...)
    end
end

@testitem "lda_c_pw: per-entry accuracy at the reproducer points" setup = [PerEntry] begin
    using .PerEntry: entries_ok, exact_entry, agrees, control_inputs, widened_ok
    f = lda_c_pw()
    # Near full polarization, 1 ± ζ formed from the channels: the ζ series along the large channel.
    @test entries_ok(f, Val(3), (1.0, 1.0e-12))
    @test agrees(-1.5535452090652343e6, exact_entry(f, Val(3), ((1.0, 1.0e-12),), :v3rho3, 3), 17)
    # The same along the large channel, n_α ≪ n_β.
    @test entries_ok(f, Val(3), (1.0e-6, 1.0e10))
    # At order 4 with u₊ = 2·n_α/n below ε_ζ: both the functional and `exact_spec` replace the
    # factor (rule 3), and v4rho4[2] is positive and below 1e-70; an independent value computed
    # without the replacement is not compared here.
    @test entries_ok(f, Val(4), (1.0e11, 1.0e27))
    @test 2 * big(1.0e11) / (big(1.0e11) + big(1.0e27)) < f.thresholds.zeta
    @test 0 < exact_entry(f, Val(4), ((1.0e11, 1.0e27),), :v4rho4, 2) < 1.0e-70
    # The value of 1 − ζ, u₋ = 2n_β/n_r.
    @test entries_ok(f, Val(2), (10.0, 1.5e-15))
    @test agrees(3.3244006560166717e8, exact_entry(f, Val(2), ((10.0, 1.5e-15),), :v2rho2, 3), 17)
    g = lda_c_pw(Float32)
    # Near full polarization in Float32.
    @test entries_ok(g, Val(2), (9.999999f-8, 9.999999f-15))
    @test agrees(8.4357867668061519e8, exact_entry(g, Val(2), ((9.999999f-8, 9.999999f-15),), :v2rho2, 3), 17)
    # The (n, ζ) chain rule in Float32 at large density near full polarization: v2rho2_αβ is a
    # remainder of its chain-rule terms (`chain_nzeta`). Order 2 is above `_float32_max_order`, so
    # the chain rule in Float32 is evaluated with `_derivatives_at`: within `float32_bound` in its
    # pure Float32 form. The default call, in Float64 rounded once, within its own form.
    for x in ((1.0f26, 1.0f20), (1.2f24, 0.0f0))
        @test entries_ok(g, Val(2), x; got = PureXC._derivatives_at(g, Val(2), x), in_float32 = true)
        @test entries_ok(g, Val(2), x)
    end
    @test 100 < PerEntry.chain_nzeta(g, Val(2), (1.0f26, 1.0f20)).v2rho2[2] < 112
    @test 100 < PerEntry.chain_nzeta(g, Val(2), (1.2f24, 0.0f0)).v2rho2[2] < 112
    # Above `_float32_max_order` the default constants in Float64: within `float32_bound`, and every
    # entry within `WIDENED_BOUND`.
    @test entries_ok(g, Val(4), (3.1619615f-7, 3.1619613f-11))
    @test widened_ok(g, Val(4), (3.1619615f-7, 3.1619613f-11))
    @test agrees(3.5917375137407915e15, exact_entry(g, Val(4), ((3.1619615f-7, 3.1619613f-11),), :v4rho4, 3), 17)
    # The (n, ζ) chain rule in Float32: v2rho2_αα = E_nn + 2E_nζ·ζ_α + E_ζζ·ζ_α² + E_ζ·ζ_αα is
    # smaller than the sum of the magnitudes of its terms by κ_nζ of 340 to 346 (`chain_nzeta`).
    # Evaluated in pure Float32 (`_derivatives_at`; order 2 is above `_float32_max_order`): within
    # `float32_bound` in its pure Float32 form. The default call within its own form.
    for h in (g, lda_c_pw_mod(Float32))
        x = (3.0f-15, 3.1622776f-14)
        @test entries_ok(h, Val(2), x; got = PureXC._derivatives_at(h, Val(2), x), in_float32 = true)
        @test entries_ok(h, Val(2), x)
        @test 340 < PerEntry.chain_nzeta(h, Val(2), (3.0f-15, 3.1622776f-14)).v2rho2[1] < 346
    end
    @test agrees(-8.713723031193262e6, exact_entry(g, Val(2), ((3.0f-15, 3.1622776f-14),), :v2rho2, 1), 17)
    # Rule 1 on the exact channel sum: the sum rounded to Float32 is n_thr, the exact sum is below
    # it, so every exact entry is 0 and every order is cut off, in Float32 (orders 0 to 2) and in
    # Float64 (orders 3 and 4).
    p7 = (2.5f-16, 7.5f-16)
    @test all(iszero, Iterators.flatten(map(PerEntry.flat, values(PerEntry.exact_at(PerEntry.exact_spec, g, Val(4), (p7,), 512)))))
    @test entries_ok(g, Val(0), p7)
    @test entries_ok(g, Val(1), p7)
    @test entries_ok(g, Val(2), p7)
    @test entries_ok(g, Val(3), p7)
    @test entries_ok(g, Val(4), p7)
    for build in (lda_c_pw, lda_c_pw_mod), T in (Float64, Float32), x in control_inputs(build(T), T)
        @test entries_ok(build(T), Val(3), x...)
    end
end
