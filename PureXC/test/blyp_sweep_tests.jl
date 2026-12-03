# The b88_x and lyp_c items over the sweeps of points at orders 0 to 10 and above, whose
# BigFloat oracles and order-11 compilation take most of the time of the BLYP tests. The shared
# references are those of `BLYPReference` in blyp_tests.jl.

# Review Focus 1: v2sigma2 at σ at the floor σ_thr² (the floor value of rule 3), at the densities
# FLOOR_DENSITIES (restricted n, and both channels at n). Oracle: `spec_v2sigma2`, (E3) and (E1)
# written out from the spec in 2000-bit BigFloat. Bound (b): 230·eps relative. Its parts:
# - c·eps·N with c = 1 and N = 132 roundings of eps/2 on the path of the σσ coefficient: 20 series
#   operations with at most 3 products per coefficient, 6 roundings each (n^(−4/3), n^(4/3) and the
#   inverse of 1 + γβ·y·h, 2 Horner steps each; the two products and the scaling of y; the 2 Horner
#   steps of `compose` for h; γβ·y·h, 1 + …, β·y·(…), the sum with C_x, the product with n^(4/3),
#   the factor −2 and the scaling of `derivatives`), 120, and the 3 scalar kernels, 12;
# - h's coefficients c₀ … c₂, within 2·`h_bound`: 12, 81 and 90.1·eps relative at every y₀ ≤ 0.085
#   (centered form), the largest raised by the cancellation below to 97·eps.
# Together 229·eps, rounded up to 230. The cancellation: at the floor y₀ = x_σ² is at most 0.085
# (restricted, n = 3e-15), and the terms of the σσ coefficient of y·h, of the inverse of
# 1 + γβ·y·h and of y times that inverse cancel by at most a factor 1.07
# (`test/scans/gga_domain.jl margins`). At n ≥ 1e-6 the same values are compared with the limits
# 4γβ²n⁻⁴ (restricted) and 2γβ²n_σ⁻⁴ (per channel) of spec section 7, which the floor value matches
# to its y₀ relative, at most 9.1e-25 there. Below about n = 1e-10 the floor value departs from the
# limit: relative −4.5e-2 at n = 3e-15 (`test/scans/gga_domain.jl floor`). Measured
# (`gga_domain.jl margins`): at most 3.3·eps against (E3), 2.7·eps against (E1), 2.8·eps and
# 0.69·eps against the limits.
@testitem "b88_x v2sigma2 at the σ floor" setup = [BLYPReference] begin
    using .BLYPReference: floor_v2sigma2_errors, FLOOR_DENSITIES, point_error
    f = b88_x()
    floor = f.thresholds.sigma_floor
    for n in FLOOR_DENSITIES
        @test xc_derivatives(f, Val(2), n, floor).v2sigma2 == xc_derivatives(f, Val(2), n, 0.0).v2sigma2
    end
    worst = floor_v2sigma2_errors()
    for k in (:restricted, :channel, :restricted_limit, :channel_limit)
        @test 0 < worst[k] <= 230
    end
    # Every output at orders 0 to 10 is finite at σ = 0 and at the floor, at n ∈ {1e-6, 1, 1e3}. At
    # n = 3e-15 some exact entries of orders 9 and 10 exceed floatmax: there `point_error` with
    # `allow = 0` is finite, which requires every entry whose exact value fits to be finite, every other one to be the
    # infinity of its exact sign, and no NaN.
    for K in 0:10, n in (3.0e-15, 1.0e-6, 1.0, 1.0e3), s in (0.0, floor)
        for (ρ, σ) in ((n, s), ((n, n / 3), (s, 0.0, s)))
            r = xc_derivatives(f, Val(K), ρ, σ)
            if n >= 1.0e-6
                @test all(x -> all(isfinite, x), values(r))
            else
                @test point_error(f, K, ρ, σ; allow = 0) < Inf
            end
        end
    end
end

# Orders 0 to 10 over the points of `sweep_points` (as for pbe_x), each at s² (restricted) or s_σ²
# (per channel) of 0, 1 and 1 − 2^−10 of the order's limit, where σ is finite, polarized with each
# σ_αβ of `sigma_ab_variants` (b88_x does not depend on σ_αβ). A Float32 call
# evaluates in Float64 above `_float32_max_order` and rounds each output. Oracle: `oracle`.
# Bounds: `point_bound`, per entry against the largest normalized coefficient of its order
# (`error_eps`); an entry whose exact value exceeds floatmax(T) must be infinite, with its sign where
# it is above the bound, and no NaN passes.
@testitem "b88_x at orders 0 to 10" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, gradient, sigma_ab_variants, sweep_points
    for T in (Float32, Float64), K in 0:10
        f = b88_x(T)
        lim = PureXC._b88_x_s2_max(T, Val(K))
        b = point_bound(f, T, K)
        for ρ in sweep_points(f, T, K), g in (big(0), big(1), big(lim) * (1 - big(2.0)^-10))
            σ0 = gradient(T, ρ, g)
            all(isfinite, σ0) || continue
            for σ in sigma_ab_variants(σ0)
                @test point_error(f, K, ρ, σ; allow = b) <= b
            end
        end
    end
end

# Orders 0 to 10 over the points of `lyp_sweep_points`, each at s² of `_lyp_c_s2_max` of 0, 1 and
# 1 − 2^−10 of the order's limit, where σ is finite. A Float32 call evaluates in Float64 above
# `_float32_max_order` and rounds each output. Oracle: `oracle`. Bounds: `point_bound`, per entry
# against the largest normalized coefficient of its order (`error_eps`); an entry whose exact value
# exceeds floatmax(T) must be infinite, with its sign where it is above the bound, and no NaN passes.
# Orders 6 to 10, whose BigFloat series dominate the cost, take `lyp_sweep_subset`, at each of the
# three s² (`lyp_orders_points`); `test/scans/gga_domain.jl lyp-run` covers every point at every
# order. In the exhaustive tier, for its runtime (its BigFloat oracle at Float32 orders 6 to 10
# dominates it); "lyp_c at orders 0 to 10, every 19th point" runs in the normal suite.
@testitem "lyp_c at orders 0 to 10" tags = [:exhaustive] setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points
    for T in (Float32, Float64), K in 0:10
        f = lyp_c(T)
        b = point_bound(f, T, K)
        for (ρ, σ) in lyp_orders_points(T, K)
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

# The points of "lyp_c at orders 0 to 10": every point at orders 0 to 2, and every 19th point of
# the list of `lyp_orders_points` at orders 3 to 10 (a stride coprime with the three s², the four
# σ_αβ and the 16 splits per density, so that every s², σ_αβ and split appears at some density).
# Oracle and bounds as
# there.
@testitem "lyp_c at orders 0 to 10, every 19th point" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points
    for T in (Float32, Float64), K in 0:10
        f = lyp_c(T)
        b = point_bound(f, T, K)
        pts = lyp_orders_points(T, K)
        for (ρ, σ) in pts[1:(K <= 2 ? 1 : 19):end]
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

# Above order 10 the point result type is concrete and the call allocates nothing, restricted and
# polarized, and the array layer gives the point outputs for lyp_c and for b88_x + lyp_c. Each array
# entry is `isequal` to its point value, or `==` where both are zero (the sign of an exact zero
# depends on the compile context).
@testitem "lyp_c above order 10: array path, type and allocations" begin
    using StrictModeTest
    f = lyp_c()
    ρp, σp = (0.3, 0.1), (0.02, 0.005, 0.01)
    @test isconcretetype(only(Base.return_types(xc_derivatives, (typeof(f), Val{11}, Float64, Float64))))
    @test isconcretetype(only(Base.return_types(xc_derivatives, (typeof(f), Val{11}, typeof(ρp), typeof(σp)))))
    xc_derivatives(f, Val(11), 0.3, 0.02)
    xc_derivatives(f, Val(11), ρp, σp)
    # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
    @test (@test_noalloc xc_derivatives(f, Val(11), 0.3, 0.02)) isa NamedTuple
    @test (@test_noalloc xc_derivatives(f, Val(11), ρp, σp)) isa NamedTuple
    ρ = [0.3 0.2 0.05; 0.1 0.2 1.0e-3]
    σ = [0.02 0.01 0.003; 0.005 -0.002 1.0e-5; 0.01 0.02 1.0e-6]
    same(a, b) = isequal(a, b) || (iszero(a) && iszero(b))
    for g in (f, XC(((1.0, b88_x()), (1.0, lyp_c()))))
        out = xc_evaluate!(xc_outputs(g, Val(11), ρ, σ), g, Val(11), ρ, σ)
        for j in axes(ρ, 2)
            p = xc_derivatives(g, Val(11), Tuple(ρ[:, j]), Tuple(σ[:, j]))
            @test all(nm -> all(i -> same(out[nm][i, j], p[nm][i]), axes(out[nm], 1)), keys(out))
        end
    end
end

# Above order 10 the order-10 domain limits apply. At n = 1e-6 and σ = 7.900298020365633e252
# (s² = s²_max(Float64, 10) = 2^888), the entries of first order in σ are formed at σ seeds
# reduced to [1, 2) where their conversion at the default seeds overflows (`_lyp_finite`):
# v11rho10sigma is 3.2397556843892266e61 (exact 3.24e61), restricted and at the split
# (1 − 1e-6, 1e-6) of nearly the same total. Every entry against its own exact value
# (`entries_ok`); v11rho11 is −Inf there, its exact value below −floatmax. The array layer gives
# the point outputs. In the exhaustive tier, for its runtime (its BigFloat oracle at order 11);
# "lyp_c above order 10 takes the order-10 limits" checks the limit in the normal suite.
@testitem "lyp_c above order 10 at the order-10 s²_max" tags = [:exhaustive] setup = [PerEntry] begin
    using .PerEntry: entries_ok
    f = lyp_c()
    σ = 7.900298020365633e252
    @test PureXC._lyp_c_s2_max(Float64, Val(11)) == PureXC._lyp_c_s2_max(Float64, Val(10)) == 0x1p888
    points = (
        (1.0e-6, σ), (1.0e-6, prevfloat(σ)),
        ((9.99999e-7, 9.99999e-13), (0.99999 * σ, 0.0, 0.0)),
    )
    for (ρ, g) in points
        d = xc_derivatives(f, Val(11), ρ, g)
        @test all(isfinite, d.v11rho10sigma)
        @test entries_ok(f, Val(11), ρ, g; got = d)
    end
    @test xc_derivatives(f, Val(11), 1.0e-6, σ).v11rho10sigma === 3.2397556843892266e61
    # Above the order-10 limit the input is rejected.
    @test_throws "xc: reduced gradient s²" xc_derivatives(f, Val(11), 1.0e-6, 2σ)
    ρ, g = [1.0e-6, 1.0e-6], [σ, prevfloat(σ)]
    out = xc_evaluate!(xc_outputs(f, Val(11), ρ, g), f, Val(11), ρ, g)
    @test all(keys(out)) do nm
        all(j -> out[nm][1, j] === xc_derivatives(f, Val(11), ρ[j], g[j])[nm], axes(out[nm], 2))
    end
end
