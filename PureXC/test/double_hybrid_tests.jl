# B2PLYP (`b2plyp`) and the PT2 fractions of an `XC`. Spec: `hyb/hyb_gga_xc_b2plyp.md`; equation
# labels (E1)–(E5) are the spec's.
@testmodule DHReference begin
    using PureXC

    # The Float64 weights of `b2plyp()`, the Float64 results of 1 − 0.53 and 1 − 0.27 (spec section
    # 5: the doubles nearest 0.47 and 0.73).
    const WEIGHTS = (0.47, 0.73)
    const BUILDS = (b88_x, lyp_c)

    # Spec section 9, Libxc 7.0.0's components weighted by 0.47 and 0.73: (ρ, σ, zk, vrho, vsigma).
    const ROWS = (
        (1.0e-6, 1.0e-14, -0.005699453529995605, -0.005399670678338421, -82136.82296555705),
        (0.01, 0.001, -0.1071319647651592, -0.14064278345806783, 0.0018580673816562254),
        (1.0, 0.5, -0.3826623485986408, -0.49953450045126085, -0.002154201662287991),
        (100.0, 1.0e4, -1.6570987449907928, -2.1942239452374555, -5.2346035419204485e-6),
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.2975387018073248, (-0.40729576075090906, -0.3318833072264227),
            (-0.010432688042025432, 0.004737646291954979, -0.031361647101582436),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.4381460555910333, (-0.5818804516451612, -0.25840260082359584),
            (-0.0019328719345306478, 0.0036173031674993834, -8.018923219138088),
        ),
    )
    # Spec section 9, restricted second derivatives: (n, σ, v2rho2, v2rhosigma, v2sigma2).
    const ROWS2 = (
        (1.0e-6, 1.0e-14, -1938.6805504756965, 5.778509980896765e9, 3.8901470344212367e18),
        (0.01, 0.001, 4.556501278325416, -35.984394373906326, 139.17261993489822),
        (1.0, 0.5, -0.16032849689255083, 0.0026004600710060255, 0.00014393605061546825),
        (100.0, 1.0e4, -0.007186030553433405, 6.890617721379191e-8, 1.9104841303926397e-12),
    )

    # `entries_ok` (of PerEntry) for `b2plyp(T)`, T in (Float64, Float32), at the orders `Ks` and the
    # points of `ROWS` and the fully polarized point of spec section 7, each result passed to `check`.
    function per_entry_check(entries_ok, Ks, check)
        for T in (Float64, Float32)
            f = b2plyp(T)
            points = (
                map(r -> (T(r[1]), T(r[2])), ROWS[1:4])..., map(r -> (T.(r[1]), T.(r[2])), ROWS[5:6])...,
                ((T(0.1), T(0)), (T(0.01), T(0), T(0))),
            )
            for K in Ks, x in points
                check(entries_ok(f, Val(K), x...))
            end
        end
        return nothing
    end

    flat(field) = field isa Tuple ? field : (field,)

    # Σᵢ|wᵢ·rᵢ| of the entry `i` of the field `name`, rᵢ the outputs of the components of `b2plyp()`
    # at order k: the scale of an entry where the weighted terms cancel (spec section 7, "Limits").
    function magnitude_sum(name, i, k, x...)
        return sum(j -> abs(WEIGHTS[j] * flat(xc_derivatives(BUILDS[j](), k, x...)[name])[i]), eachindex(WEIGHTS))
    end
end

# Reference rows of spec section 9: six rows at orders 0 and 1, and the four restricted rows at
# order 2. Tolerance (a): 1e-6 relative, the accuracy floor against Libxc; vsigma at n = 0.01,
# σ = 1e-3, where B88 and LYP cancel by κ_sum = 279 (spec section 7), relative to Σᵢ|wᵢ·rᵢ| of the
# components instead of the result.
@testitem "b2plyp reference values" setup = [DHReference] begin
    using .DHReference: ROWS, ROWS2, magnitude_sum, flat
    near(got, want, scale = abs(want)) = abs(got - want) <= 1.0e-6 * scale
    for (ρ, σ, zk, vrho, vsigma) in ROWS
        r = xc_derivatives(b2plyp(), Val(1), ρ, σ)
        @test near(PureXC.zk(r.e, ρ), zk)
        @test all(i -> near(flat(r.vrho)[i], flat(vrho)[i]), eachindex(flat(vrho)))
        for i in eachindex(flat(vsigma))
            scale = ρ == 0.01 ? magnitude_sum(:vsigma, i, Val(1), ρ, σ) : abs(flat(vsigma)[i])
            @test near(flat(r.vsigma)[i], flat(vsigma)[i], scale)
        end
    end
    # The vsigma entry of the cancellation row is held to its κ_sum-scaled bound: Σᵢ|wᵢ·rᵢ| = 0.518.
    @test 0.5 < magnitude_sum(:vsigma, 1, Val(1), 0.01, 0.001) < 0.52
    for (n, σ, v2rho2, v2rhosigma, v2sigma2) in ROWS2
        r = xc_derivatives(b2plyp(), Val(2), n, σ)
        @test near(r.v2rho2, v2rho2)
        @test near(r.v2rhosigma, v2rhosigma)
        @test near(r.v2sigma2, v2sigma2)
    end
end

# (E3): every output at orders 0 to 4 is 0.47·b88_x + 0.73·lyp_c of the component calls, each with
# its own thresholds (rule 1 of spec section 7), restricted and polarized, at the reference inputs
# and at the fully polarized (0.1, 0), σ = (0.01, 0, 0) of section 7 ("Limits"). Oracle: the
# component calls; bound (b) of `weighted_sum_ok`, relative to Σᵢ|wᵢ·rᵢ|.
@testitem "b2plyp is the weighted sum of its components" setup = [DHReference, HybridReference] begin
    using .DHReference: ROWS, WEIGHTS, BUILDS
    using .HybridReference: identity_ok
    f = b2plyp()
    @test map(first, f.terms) === WEIGHTS
    fs = map(b -> b(), BUILDS)
    points = ((map(r -> (r[1], r[2]), ROWS))..., ((0.1, 0.0), (0.01, 0.0, 0.0)), ((0.0, 0.1), (0.0, 0.0, 0.01)))
    for K in 0:4, x in points
        @test identity_ok(f, fs, WEIGHTS, Val(K), x...)
    end
end

# Spec section 7, rule 2: at restricted n = 5e-15, σ = 1e-30 LYP is cut off (n < 1e-14) and the
# sum is 0.47·b88_x alone (`==`: 0.73·0 = 0 and x + 0 = x); at n = 2e-15 both terms are cut off
# (B88 per channel at n/2 = 1e-15) and every output is zero (`==`).
@testitem "b2plyp between the component thresholds" setup = [DHReference] begin
    using .DHReference: flat
    for K in 0:2
        r = xc_derivatives(b2plyp(), Val(K), 5.0e-15, 1.0e-30)
        b = xc_derivatives(b88_x(), Val(K), 5.0e-15, 1.0e-30)
        @test all(iszero, Iterators.flatten(map(flat, values(xc_derivatives(lyp_c(), Val(K), 5.0e-15, 1.0e-30)))))
        @test all(name -> r[name] == 0.47 * b[name], keys(r))
        @test r.e != 0
        z = xc_derivatives(b2plyp(), Val(K), 2.0e-15, 1.0e-30)
        @test all(iszero, Iterators.flatten(map(flat, values(z))))
    end
end

# Spec sections 5 and 6 (fact 2): the exact-exchange fraction a_x and the PT2 fractions (c, c) are
# stored and reported, the weights derived from them; `pt2_fractions` of an XC is its own `pt2`
# plus Σᵢ wᵢ·pt2_fractions(fᵢ), added in that order, so the nested value is exact by construction.
# Neither fraction enters an output (E4)–(E5).
@testitem "b2plyp fractions" begin
    f = b2plyp()
    @test exx_fraction(f) == 0.53
    @test pt2_fractions(f) == (0.27, 0.27)
    @test f.terms[1][1] == 0.47
    @test f.terms[2][1] == 0.73
    @test pt2_fractions(pbe()) == (0.0, 0.0)
    @test pt2_fractions(b88_x()) == (0.0, 0.0)
    @test pt2_fractions(b3lyp()) == (0.0, 0.0)
    @test pt2_fractions(lyp_c(Float32)) === (0.0f0, 0.0f0)
    @test pt2_fractions(XC(((0.5, b2plyp()),); pt2 = (0.1, 0.2))) == (0.1 + 0.5 * 0.27, 0.2 + 0.5 * 0.27)
    # Three terms: own + (t₁ + (t₂ + t₃)) is 0.5860000000000001 in Float64, while the terms summed
    # in reverse order, or added to own one by one, give 0.586.
    t = (0.3 * 0.27, 0.6 * 0.27, 0.9 * 0.27)
    nested = XC(((0.3, b2plyp()), (0.6, b2plyp()), (0.9, b2plyp())); pt2 = (0.1, 0.1))
    @test pt2_fractions(nested) === (0.1 + (t[1] + (t[2] + t[3])), 0.1 + (t[1] + (t[2] + t[3])))
    @test pt2_fractions(nested)[1] == 0.5860000000000001
    @test pt2_fractions(XC(((1, pbe_x()),); pt2 = (0.25, 0.5))) == (0.25, 0.5)
    @test XC(((1, pbe_x()),)).pt2 === (0.0, 0.0)
    # Other fractions give the weights 1 − ax and 1 − c: the Float64 results of 1 − 0.5 and 1 − 0.3.
    g = b2plyp(; ax = 0.5, c = 0.3)
    @test map(first, g.terms) == (0.5, 0.7)
    @test exx_fraction(g) == 0.5
    @test pt2_fractions(g) == (0.3, 0.3)
    # The fractions do not enter the outputs: the XC with exx and pt2 equals the same sum without.
    plain = XC(((0.47, b88_x()), (0.73, lyp_c())))
    for x in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01))), K in 0:2
        @test xc_derivatives(f, Val(K), x...) == xc_derivatives(plain, Val(K), x...)
    end
end

# ax and c as series variables: e depends on ax only through w₁ = 1 − ax and on c only through
# w₂ = 1 − c, so ∂e/∂ax = −e_b88 and ∂e/∂c = −e_lyp exactly (the coefficient of the variable in the
# weight is −1 and the other weight is a constant series), and the reported fractions are those
# same series (spec section 5).
@testitem "b2plyp fraction gradient" begin
    using PureTaylor
    ax = variable(Val(1), Val(1), Val(1), 0.53)
    c = variable(Val(1), Val(1), Val(1), 0.27)
    fa, fc = b2plyp(; ax), b2plyp(; c)
    @test exx_fraction(fa) === ax
    @test pt2_fractions(fc) === (c, c)
    for (ρ, σ) in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01)))
        ea, ec = energy_density(fa, ρ, σ), energy_density(fc, ρ, σ)
        @test ea isa Taylor
        @test derivatives(ea, (1.0,))[2] == -energy_density(b88_x(), ρ, σ)
        @test derivatives(ec, (1.0,))[2] == -energy_density(lyp_c(), ρ, σ)
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(fa, Val(1), ρ, σ)
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(fc, Val(1), ρ, σ)
    end
end

# A `Taylor` pt2 fraction makes an `XC{<:Taylor}` that `xc_derivatives` refuses, and it counts in
# the check that every `Taylor` number of an XC shares one type.
@testitem "Taylor PT2 fractions" begin
    using PureTaylor
    c = variable(Val(1), Val(1), Val(1), 0.27)
    x = XC(((1, b88_x()), (1, lyp_c())); pt2 = (c, 0.1))
    @test x isa XC{typeof(c)}
    @test x.pt2 === (c, PureXC._to_number_type(typeof(c), 0.1))
    @test x.exx === PureXC._to_number_type(typeof(c), 0)
    @test PureXC._has_taylor(x)
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(x, Val(1), 0.3, 0.02)
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(x, Val(0), (0.3, 0.1), (0.02, 0.005, 0.01))
    w2 = variable(Val(2), Val(1), Val(2), 0.5)
    @test_throws "xc: the Taylor numbers of an XC must share one type" XC(((w2, b88_x()),); pt2 = (c, 0.0))
    @test_throws "xc: the Taylor numbers of an XC must share one type" XC(((1, b88_x()),); pt2 = (0.0, w2), exx = c)
    @test_throws "xc: the Taylor numbers of an XC must share one type" XC(((1, b88_x()),); pt2 = (c, w2))
end

# The number type: `b2plyp(Float32)` is an XC{Float32} with Float32 weights and fractions, and the
# conversions keep exx and pt2, each converted. b2plyp() has the ε_ζ 2.220446049250313e-16 of its
# terms, below the floor eps(Float32) of a Float32 threshold, so it has no Float32 conversion (as
# b3lyp()); b2plyp(Float32) converts to Float64 and to BigFloat exactly, and b2plyp() to BigFloat.
@testitem "b2plyp number type" begin
    f = b2plyp(Float32)
    @test f isa XC{Float32}
    @test f.pt2 === (0.27f0, 0.27f0)
    @test f.exx === 0.53f0
    @test map(first, f.terms) === (Float32(0.47), Float32(0.73))
    @test exx_fraction(f) === 0.53f0
    @test pt2_fractions(f) === (0.27f0, 0.27f0)
    @test_throws "below its floor" PureXC._with_number_type(b2plyp(), Float32)
    g = PureXC._with_number_type(f, Float64)
    @test g isa XC{Float64}
    @test g.exx === Float64(0.53f0)
    @test g.pt2 === (Float64(0.27f0), Float64(0.27f0))
    w = PureXC._widened(f, Float64)
    @test w isa XC{Float64}
    @test w.exx === Float64(0.53f0)
    @test w.pt2 === (Float64(0.27f0), Float64(0.27f0))
    b = PureXC._with_number_type(b2plyp(), BigFloat)
    @test b.exx == big(0.53)
    @test b.pt2 == (big(0.27), big(0.27))
    @test PureXC._widened(f, BigFloat).pt2 == (big(0.27f0), big(0.27f0))
end

# Each output entry at orders 0 to 3 against its own exact value (`entries_ok` of PerEntry: 1e-6
# relative in Float64; `float32_bound` of the XC, (b), in Float32, in pure Float32 up to
# `_float32_max_order` and widened above it), restricted and polarized, at the reference inputs of
# spec section 9 and at the fully polarized point of section 7. Oracle: `exact_spec`, 512 bits. Every
# entry is held to its bound, whatever its κ_sum = Σᵢ|wᵢ·eᵢ|/|Σᵢ wᵢ·eᵢ|.
@testitem "PerEntry: b2plyp at orders 0 to 3" setup = [PerEntry, DHReference] begin
    using .PerEntry: entries_ok
    using .DHReference: per_entry_check
    per_entry_check(entries_ok, 0:3, ok -> @test ok)
end

# Orders 4 to 10 of the item above. Runs only with PUREXC_SWEEP=1.
@testitem "PerEntry: b2plyp at orders 4 to 10" tags = [:sweep] setup = [PerEntry, DHReference] begin
    using .PerEntry: entries_ok
    using .DHReference: per_entry_check
    per_entry_check(entries_ok, 4:10, ok -> @test ok)
end

# `b2plyp(Float32)` with Float32 inputs is Float32 and evaluates in Float32 up to its
# `_float32_max_order` (1, measured by `test/scans/xc_float32_order.jl`); at the band points of the
# Libxc runner below its grid no output at orders 0 to 3 is NaN, and an output is infinite only where
# its exact value exceeds floatmax(Float32). Oracle of a non-finite output: the function the call
# evaluates in 256-bit BigFloat, the XC converted exactly (`_with_number_type`) up to
# `_float32_max_order` and the default terms with the Float32 thresholds (`_widened`) above it.
@testitem "b2plyp(Float32) stays Float32" setup = [HybridReference] begin
    using .HybridReference: HybridReference as H
    using Test
    f = b2plyp(Float32)
    k32 = PureXC._float32_max_order(typeof(f))
    @test k32 == 1
    for K in 0:k32
        @test PureXC._evaluation_type(f, Float32, Val(K)) === Float32
        @test (@inferred xc_derivatives(f, Val(K), 0.3f0, 0.02f0)).e isa Float32
        @test (@inferred xc_derivatives(f, Val(K), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))).e isa Float32
    end
    @test PureXC._evaluation_type(f, Float32, Val(k32 + 1)) === Float64
    oracle(K) = K <= k32 ? PureXC._with_number_type(f, BigFloat) : PureXC._widened(f, BigFloat)
    bad = Ref(0)
    for spin in (:restricted, :polarized), x in H.band_points(spin), K in 0:3
        PureXC._inputs_ok(f, Val(K), x...) || continue
        r = xc_derivatives(f, Val(K), x...)
        all(field -> all(isfinite, H.flat(field)), r) && continue
        w = setprecision(BigFloat, 256) do
            PureXC._xc_derivatives_unchecked(oracle(K), Val(K), map(v -> v isa Tuple ? big.(v) : big(v), x)...)
        end
        for name in keys(r), (g, e) in zip(H.flat(r[name]), H.flat(w[name]))
            isfinite(g) && continue
            ok = isinf(g) && abs(e) > floatmax(Float32) && sign(g) == sign(e)
            ok || (bad[] += 1; println("b2plyp(Float32) at ", x, " K = ", K, ": ", name, " = ", g, ", exact ", Float64(e)))
        end
    end
    @test bad[] == 0
end

@testitem "b2plyp allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32)
        f = b2plyp(T)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))
        xc_derivatives(f, Val(2), ρ, σ)
        xc_derivatives(f, Val(2), ρp, σp)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ, σ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp, σp)) isa NamedTuple
        for K in (0, 2)
            r, s = T[0.3, 1.0e-13, 2.0], T[0.02, 0.0, 0.5]
            out = xc_outputs(f, Val(K), r, s)
            xc_evaluate!(out, f, Val(K), r, s)
            @test (@test_noalloc xc_evaluate!(out, f, Val(K), r, s)) === out
            rp = T[0.3 1.0e-13 2.0; 0.1 0.0 1.0]
            sp = T[0.02 0.0 0.5; 0.005 0.0 0.1; 0.01 0.0 0.3]
            outp = xc_outputs(f, Val(K), rp, sp)
            xc_evaluate!(outp, f, Val(K), rp, sp)
            @test (@test_noalloc xc_evaluate!(outp, f, Val(K), rp, sp)) === outp
        end
    end
end
