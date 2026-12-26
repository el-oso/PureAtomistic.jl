# The b88_x and lyp_c items over the sweeps of points at orders 0 to 4, whose
# BigFloat oracles take most of the time of the BLYP tests. The shared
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
    # Every output at orders 0 to 4 is finite at σ = 0 and at the floor, at n ∈ {1e-6, 1, 1e3}. At
    # n = 3e-15 an exact entry may exceed floatmax: there `point_error` with
    # `allow = 0` is finite, which requires every entry whose exact value fits to be finite, every other one to be the
    # infinity of its exact sign, and no NaN.
    for K in 0:4, n in (3.0e-15, 1.0e-6, 1.0, 1.0e3), s in (0.0, floor)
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

# Orders 0 to 4 over the points of `sweep_points` (as for pbe_x), each at s² (restricted) or s_σ²
# (per channel) of 0, 1 and 1 − 2^−10 of the order's limit, where σ is finite, polarized with each
# σ_αβ of `sigma_ab_variants` (b88_x does not depend on σ_αβ). A Float32 call
# evaluates in Float64 above `_float32_max_order` and rounds each output. Oracle: `oracle`.
# Bounds: `point_bound`, per entry against the largest normalized coefficient of its order
# (`error_eps`); an entry whose exact value exceeds floatmax(T) must be infinite, with its sign where
# it is above the bound, and no NaN passes.
@testitem "b88_x at orders 0 to 3" setup = [BLYPReference] begin
    using .BLYPReference: b88_order_sweep
    b88_order_sweep(0:3, (e, b) -> @test e <= b)
end

# Order 4 of the sweep above. Runs only with PUREXC_SWEEP=1.
@testitem "b88_x at order 4" tags = [:sweep] setup = [BLYPReference] begin
    using .BLYPReference: b88_order_sweep
    b88_order_sweep(4:4, (e, b) -> @test e <= b)
end

# Orders 0 to 4 over the points of `lyp_sweep_points`, each at s² of `_lyp_c_s2_max` of 0, 1 and
# 1 − 2^−10 of the order's limit, where σ is finite. A Float32 call evaluates in Float64 above
# `_float32_max_order` and rounds each output. Oracle: `oracle`. Bounds: `point_bound`, per entry
# against the largest normalized coefficient of its order (`error_eps`); an entry whose exact value
# exceeds floatmax(T) must be infinite, with its sign where it is above the bound, and no NaN passes.
# This item takes every point at orders 0 to 2, and every 19th point of the list of
# `lyp_orders_points` at orders 3 and 4 (a stride coprime with the three s², the four σ_αβ and the 16
# splits per density, so that every s², σ_αβ and split appears at some density); the exhaustive tier
# "lyp_c at orders 0 to 4, every point" takes them all.
@testitem "lyp_c at orders 0 to 4, every point" tags = [:exhaustive] setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points, lyp_weak_points
    for T in (Float32, Float64), K in 0:4
        f = lyp_c(T)
        b = point_bound(f, T, K)
        for (ρ, σ) in [lyp_orders_points(T, K); lyp_weak_points(T, K)]
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end

@testitem "lyp_c at orders 0 to 4" setup = [BLYPReference] begin
    using .BLYPReference: point_error, point_bound, lyp_orders_points, lyp_weak_points
    for T in (Float32, Float64), K in 0:4
        f = lyp_c(T)
        b = point_bound(f, T, K)
        pts = lyp_orders_points(T, K)
        for (ρ, σ) in [pts[1:(K <= 2 ? 1 : 19):end]; lyp_weak_points(T, K)]
            @test point_error(f, K, ρ, σ; allow = b) <= b
        end
    end
end
