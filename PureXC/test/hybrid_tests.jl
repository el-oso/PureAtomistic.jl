# B3LYP (`b3lyp`), mixed-family sums and the exact-exchange fraction. Spec:
# `hyb/hyb_gga_xc_b3lyp.md`; equation labels (E1)–(E5) are the spec's.
@testmodule HybridReference begin
    using PureXC

    # The Float64 weights of `b3lyp()`, the Float64 results of (1 − 0.2) − 0.72, 0.72, 1 − 0.81 and
    # 0.81 (spec section 5, Libxc's reported weights).
    const WEIGHTS = (0.08000000000000007, 0.72, 0.18999999999999995, 0.81)
    const BUILDS = (lda_x, b88_x, lda_c_vwn_rpa, lyp_c)

    # The outputs `r` of an LDA in the field layout of the GGA outputs `like`: the fields of `r` where
    # `like` has them, zeros of each field's shape for every field with a σ derivative.
    function in_layout(r::NamedTuple, like::NamedTuple)
        return map(keys(like)) do name
            haskey(r, name) ? r[name] : (like[name] isa Tuple ? map(zero, like[name]) : zero(like[name]))
        end |> v -> NamedTuple{keys(like)}(Tuple(v))
    end

    # The outputs of the functional `f` at (ρ, σ) in the GGA layout of `like`.
    component(f, k, ρ, σ, like) = PureXC.family(f) === :lda ? in_layout(xc_derivatives(f, k, ρ), like) : xc_derivatives(f, k, ρ, σ)

    flat(field) = field isa Tuple ? field : (field,)

    # Whether every entry of `got` is within 4·eps(Float64)·Σᵢ|wᵢ·rᵢ| of Σᵢ wᵢ·rᵢ formed exactly in
    # BigFloat, rᵢ the entries of the component calls `rs` and wᵢ the weights `ws`. Bound (b), c = 1,
    # m = 4 terms: each weighted term wᵢ·rᵢ is rounded once and each of the three sums once, every
    # rounding within eps/2 of at most Σᵢ|wᵢ·rᵢ| (one rounding per term). Measured against Σᵢ|wᵢ·rᵢ|,
    # not the result: at points of cancellation between exchange and correlation the result is far
    # smaller (spec section 7, "Limits": v2rho2_αα = 3.15 against Σᵢ|wᵢ·rᵢ| = 6.6e3). Where every
    # term is 0 the entry must be 0.
    function weighted_sum_ok(got::NamedTuple, ws, rs)
        ok = true
        for name in keys(got), (i, g) in enumerate(flat(got[name]))
            terms = [big(ws[j]) * big(flat(rs[j][name])[i]) for j in eachindex(ws)]
            want, scale = sum(terms), sum(abs, terms)
            good = abs(big(g) - want) <= 4 * eps(Float64) * scale
            good || println("HybridReference: ", name, "[", i, "] = ", g, ", weighted sum ", Float64(want), ", Σ|wr| ", Float64(scale))
            ok &= good
        end
        return ok
    end

    # `weighted_sum_ok` of `xc` against its components `fs` with weights `ws` at order k.
    function identity_ok(xc, fs, ws, k, ρ, σ)
        got = xc_derivatives(xc, k, ρ, σ)
        return weighted_sum_ok(got, ws, map(f -> component(f, k, ρ, σ, got), fs))
    end

    # The Float32 points below the Libxc oracle grid of the Libxc runner (`band_points(:gga, spin)`
    # of `test/libxc/runtests.jl`): n = 1e-12 and 21 log-spaced values over [1e-12, 1e-11]; σ = 0 and
    # 10^m for m = −40 … −28 (restricted σ; polarized σ_cc in each channel that is not empty, with
    # σαβ = ±√σαα·√σββ); polarized splits with one channel empty in either order, equal channels
    # and 9:1, and the point ((0, 1.1215681e-12), (0, −0, 0)).
    function band_points(spin)
        ns = unique(Float32[1.0f-12; Float32.(exp10.(range(-12, -11; length = 21)))])
        splits(n) = ((n, 0.0f0), (0.0f0, n), (n / 2, n / 2), (Float32(0.9 * n), Float32(0.1 * n)))
        σs = Float32[0; Float32.(exp10.(-40:-28))]
        spin === :restricted && return [(n, σ) for n in ns for σ in σs]
        pts = Tuple{NTuple{2, Float32}, NTuple{3, Float32}}[((0.0f0, 1.1215681f-12), (0.0f0, -0.0f0, 0.0f0))]
        for n in ns, ρ in splits(n), σ in σs
            a, b = iszero(ρ[1]) ? 0.0f0 : σ, iszero(ρ[2]) ? 0.0f0 : σ
            c = sqrt(a) * sqrt(b)
            push!(pts, (ρ, (a, c, b)), (ρ, (a, -c, b)))
        end
        return pts
    end
end

# Reference rows of spec section 9 (Libxc 7.0.0 in Float64), orders 0 and 1. Tolerance (a): 1e-6
# relative, the accuracy floor of the design against Libxc.
@testitem "b3lyp reference values" begin
    rel(a, b) = abs(a - b) / abs(b)
    restricted = (
        (1.0e-6, 1.0e-14, -0.010896648651279595, -0.010950685066609674, -125826.62242978702),
        (0.01, 0.001, -0.19167948539717838, -0.22200021963323707, -0.10690209733501797),
        (1.0, 0.5, -0.6482394766934618, -0.8469968114524564, -0.0034053652212550885),
        (100.0, 1.0e4, -2.8193330955908102, -3.7348985526386365, -8.062958120892365e-6),
    )
    for (n, σ, zk, vrho, vsigma) in restricted
        r = xc_derivatives(b3lyp(), Val(1), n, σ)
        @test rel(PureXC.zk(r.e, n), zk) <= 1.0e-6
        @test rel(r.vrho, vrho) <= 1.0e-6
        @test rel(r.vsigma, vsigma) <= 1.0e-6
    end
    polarized = (
        (
            (0.3, 0.1), (0.02, 0.005, 0.01), -0.5056317487852295, (-0.6965291601121913, -0.5504056685305143),
            (-0.01563502080374612, 0.005256840406141826, -0.05039117418076152),
        ),
        (
            (1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), -0.7566747003909869, (-1.0027012671575712, -0.3672516286850385),
            (-0.002959728708601681, 0.004013719952978769, -12.28545559339804),
        ),
    )
    for (ρ, σ, zk, vrho, vsigma) in polarized
        r = xc_derivatives(b3lyp(), Val(1), ρ, σ)
        @test rel(PureXC.zk(r.e, ρ), zk) <= 1.0e-6
        @test all(i -> rel(r.vrho[i], vrho[i]) <= 1.0e-6, 1:2)
        @test all(i -> rel(r.vsigma[i], vsigma[i]) <= 1.0e-6, 1:3)
    end
end

# (E4): every output is the weighted sum of the outputs of lda_x, gga_x_b88, lda_c_vwn_rpa and
# gga_c_lyp, an LDA contributing zero to every σ derivative, each component with its own thresholds
# (rule 1 of spec section 7). Oracle: the component calls; bound (b) of `weighted_sum_ok`.
@testitem "b3lyp is the weighted sum of its components" setup = [HybridReference] begin
    using .HybridReference: HybridReference as H
    restricted = ((1.0e-6, 1.0e-14), (0.01, 0.001), (1.0, 0.5), (100.0, 1.0e4), (5.0e-15, 0.0), (1.5e-15, 0.0))
    polarized = (
        ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)),
        # Fully polarized, in either order.
        ((0.3, 0.0), (0.02, 0.0, 0.0)), ((0.0, 0.3), (0.0, 0.0, 0.02)),
        # The Review Focus 3 densities split evenly: LYP cut off, and only VWN left.
        ((2.5e-15, 2.5e-15), (0.0, 0.0, 0.0)), ((7.5e-16, 7.5e-16), (0.0, 0.0, 0.0)),
    )
    f = b3lyp()
    fs = map(b -> b(), H.BUILDS)
    for K in 0:3, x in (restricted..., polarized...)
        @test H.identity_ok(f, fs, H.WEIGHTS, Val(K), x...)
    end
end

# Review Focus 3, spec section 7 ("Libxc behavior"): restricted n = 5e-15, σ = 0, where LYP is cut
# off (n < 1e-14), and n = 1.5e-15, where lda_x and gga_x_b88 are cut off as well (each channel
# 7.5e-16 < 1e-15) and only VWN is left. Tolerance (a): 1e-6 relative against Libxc's zk.
@testitem "b3lyp between the component thresholds" begin
    for (n, zk) in ((5.0e-15, -1.758553890019077e-5), (1.5e-15, -5.049046235088316e-6))
        e = xc_derivatives(b3lyp(), Val(0), n, 0.0).e
        @test abs(PureXC.zk(e, n) - zk) <= 1.0e-6 * abs(zk)
    end
    # LYP is zero at 5e-15, the exchange terms at 1.5e-15.
    @test xc_derivatives(lyp_c(), Val(0), 5.0e-15, 0.0).e == 0
    @test xc_derivatives(b88_x(), Val(0), 1.5e-15, 0.0).e == 0
    @test xc_derivatives(lda_x(), Val(0), 1.5e-15).e == 0
end

# The field layout of a mixed-family sum: an LDA term fills the fields without a σ derivative and
# leaves every σ field an exact zero (structural zeros, `==`).
@testitem "mixed-family layout" setup = [HybridReference] begin
    using .HybridReference: HybridReference as H
    ρs = (0.3, (0.3, 0.1))
    σs = (0.02, (0.02, 0.005, 0.01))
    for (ρ, σ) in zip(ρs, σs), K in 0:3
        @test keys(xc_derivatives(b3lyp(), Val(K), ρ, σ)) == keys(xc_derivatives(b88_x(), Val(K), ρ, σ))
        # An XC of lda_x alone, weight 1, as a term of a GGA sum: its outputs in the GGA layout.
        inner = XC(((1, lda_x()),))
        r = PureXC._term_outputs(PureXC._evaluate_unrounded, inner, Val(K), ρ, σ)
        l = xc_derivatives(lda_x(), Val(K), ρ)
        @test keys(r) == keys(xc_derivatives(pbe_c(), Val(K), ρ, σ))
        for name in keys(r)
            if occursin("sigma", String(name))
                @test all(==(0), H.flat(r[name]))
            else
                @test r[name] == l[name]
            end
        end
        # An LDA-family XC as a term of a GGA XC: the sum of lda_x, lda_c_pw and pbe_c, its σ fields
        # those of pbe_c alone (each LDA σ field is an exact zero, and 0 + x = x).
        lda = XC(((1, lda_x()), (1, lda_c_pw())))
        g = XC(((1, lda), (1, pbe_c())))
        got = xc_derivatives(g, Val(K), ρ, σ)
        @test H.weighted_sum_ok(got, (1, 1, 1), map(f -> H.component(f, Val(K), ρ, σ, got), (lda_x(), lda_c_pw(), pbe_c())))
        c = xc_derivatives(pbe_c(), Val(K), ρ, σ)
        for name in keys(got)
            occursin("sigma", String(name)) && @test got[name] == c[name]
        end
    end
    lda = XC(((1, lda_x()), (1, lda_c_pw())))
    @test PureXC.family(lda) === :lda
    @test PureXC.family(b3lyp()) === :gga
    @test PureXC.family(XC(((1, lda), (1, pbe_c())))) === :gga
    # An LDA-family XC takes ρ alone.
    @test xc_derivatives(lda, Val(1), 0.3).vrho == xc_derivatives(lda_x(), Val(1), 0.3).vrho + xc_derivatives(lda_c_pw(), Val(1), 0.3).vrho
    @test xc_derivatives(lda, Val(1), (0.3, 0.1)) isa NamedTuple
    @test_throws "xc: an XC of LDA terms takes ρ alone" xc_derivatives(lda, Val(1), 0.3, 0.02)
    @test_throws "xc: an XC of LDA terms takes ρ alone" xc_derivatives(lda, Val(1), (0.3, 0.1), (0.02, 0.005, 0.01))
    @test_throws "xc: an XC of LDA terms takes ρ alone" xc_evaluate!(xc_outputs(lda, Val(1), [0.3], [0.02]), lda, Val(1), [0.3], [0.02])
    # The structural map itself, polarized at order 2.
    m = PureXC._lda_in_gga(Val(2), Val(2), xc_derivatives(lda_x(), Val(2), (0.3, 0.1)))
    @test keys(m) == keys(xc_derivatives(pbe_c(), Val(2), (0.3, 0.1), (0.02, 0.005, 0.01)))
    @test m.vsigma === (0.0, 0.0, 0.0)
    @test m.v2rhosigma === ntuple(_ -> 0.0, 6)
    @test m.v2sigma2 === ntuple(_ -> 0.0, 6)
end

# The number type of an XC: the promotion of its terms' number types (and of a `Taylor` weight or
# `exx`); plain weights and `exx` are converted to it.
@testitem "XC number type" begin
    using PureTaylor
    x = XC(((0.5, lda_x(Float32)), (0.5, pbe_c(Float32))))
    @test x isa XC{Float32}
    @test all(t -> t[1] isa Float32, x.terms)
    @test x.exx === 0.0f0
    @test b3lyp(Float32) isa XC{Float32}
    @test exx_fraction(b3lyp(Float32)) isa Float32
    @test exx_fraction(b3lyp(Float32)) == 0.2f0
    @test all(t -> t[1] isa Float32, b3lyp(Float32).terms)
    w = variable(Val(1), Val(1), Val(1), 0.5)
    xt = XC(((w, pbe_x()),))
    # A `Taylor` weight, `exx` or term wins the join with plain number types; plain weights and
    # `exx` become constant series of that type.
    @test xt isa XC{typeof(w)}
    @test xt.terms[1][1] === w
    @test xt.exx === PureXC._to_number_type(typeof(w), 0)
    xe = XC(((1, pbe_x()), (0.5, lda_x())); exx = w)
    @test xe isa XC{typeof(w)}
    @test xe.exx === w
    @test xe.terms[2][1] === PureXC._to_number_type(typeof(w), 0.5)
    κ = variable(Val(1), Val(1), Val(1), pbe_x().κ)
    fκ = PureXC.PBEExchange{typeof(κ)}(κ, pbe_x().μ, pbe_x().thresholds)
    @test XC(((1, fκ), (1, pbe_c()))) isa XC{typeof(κ)}
    @test XC(((1, pbe_c()), (2, XC(((1, fκ),))))) isa XC{typeof(κ)}
    w2 = variable(Val(2), Val(1), Val(2), 0.5)
    @test_throws "xc: the Taylor numbers of an XC must share one type" XC(((w, lda_x()), (w2, pbe_x())))
    @test_throws "xc: the Taylor numbers of an XC must share one type" XC(((w, lda_x()), (1, pbe_x())); exx = w2)
    t = lda_x().thresholds
    lreal = PureXC.LDAExchange{Real}(PureXC.Thresholds{Real}(t.density, t.sigma, t.zeta, t.sigma_floor))
    @test_throws "xc: the number type of an XC must be concrete, got Real" XC(((1.0, lreal),))
    @test PureXC._has_taylor(xt)
    @test PureXC._has_taylor(XC(((1, pbe_x()),); exx = w))
    @test !PureXC._has_taylor(b3lyp())
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(xt, Val(1), 0.3, 0.02)
    @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(xt, Val(0), (0.3, 0.1), (0.02, 0.005, 0.01))
    # Conversion keeps the weights and exx, converted. b3lyp() has ε_ζ = 2.220446049250313e-16, below
    # the floor eps(Float32) of a Float32 threshold, so it has no Float32 conversion; b3lyp(Float32)
    # converts to Float64, each weight exactly.
    @test_throws "below its floor" PureXC._with_number_type(b3lyp(), Float32)
    f = PureXC._with_number_type(b3lyp(Float32), Float64)
    @test f isa XC{Float64}
    @test map(t -> t[1], f.terms) === Float64.(Float32.((0.08000000000000007, 0.72, 0.18999999999999995, 0.81)))
    @test f.exx === Float64(0.2f0)
    b = PureXC._with_number_type(b3lyp(), BigFloat)
    @test map(t -> t[1], b.terms) == big.((0.08000000000000007, 0.72, 0.18999999999999995, 0.81))
    @test b.exx == big(0.2)
end

# The exact-exchange fraction (E5): stored in the XC and reported, never part of an output.
@testitem "exact-exchange fraction" setup = [HybridReference] begin
    using .HybridReference: HybridReference as H
    @test exx_fraction(b3lyp()) == 0.2
    @test exx_fraction(pbe()) == 0
    @test exx_fraction(lda_x()) == 0
    @test exx_fraction(lyp_c(Float32)) === 0.0f0
    # Exact in Float64: 0.1 + 0.5·0.2 = 0.1 + 0.1 = 0.2.
    @test exx_fraction(XC(((0.5, b3lyp()),); exx = 0.1)) == 0.2
    # The weights follow (a₀, a_x, a_c) by (E3) (spec section 5, Libxc's ext-params probe): the
    # Float64 results of 1 − 0.25 − 0.5 = 0.25 and 1 − 0.7.
    f = b3lyp(; a0 = 0.25, ax = 0.5, ac = 0.7)
    ws = map(t -> t[1], f.terms)
    @test ws == (0.25, 0.5, 0.30000000000000004, 0.7)
    @test exx_fraction(f) == 0.25
    fs = map(b -> b(), H.BUILDS)
    for x in ((0.01, 1.0e-3), (1.0, 0.5), (0.3, 0.07)), K in 0:2
        @test H.identity_ok(f, fs, (0.25, 0.5, 0.30000000000000004, 0.7), Val(K), x...)
    end
    # Exact exchange does not enter the outputs: an XC with exx = 0.5 equals the same sum without.
    g = XC(((1, lda_x()), (1, lyp_c())); exx = 0.5)
    @test xc_derivatives(g, Val(2), 0.3, 0.02) == xc_derivatives(XC(((1, lda_x()), (1, lyp_c()))), Val(2), 0.3, 0.02)
end

# a₀ as a series variable: e depends on it only through w₁ = 1 − a₀ − a_x, so ∂e/∂a₀ = −e_lda_x
# exactly (the coefficient of the variable in w₁ is −1, and the other weights are plain), and the
# reported fraction is that a₀ (spec section 6, fact 3).
@testitem "b3lyp fraction gradient" begin
    using PureTaylor
    a0 = variable(Val(1), Val(1), Val(1), 0.2)
    f = b3lyp(; a0)
    @test exx_fraction(f) === a0
    for (ρ, σ) in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01)))
        e = energy_density(f, ρ, σ)
        @test e isa Taylor
        @test derivatives(e, (1.0,))[2] == -energy_density(lda_x(), ρ)
        @test_throws "xc: xc_derivatives needs a functional" xc_derivatives(f, Val(1), ρ, σ)
    end
end

# An input that any term rejects is rejected.
@testitem "b3lyp input errors" begin
    @test_throws "xc: σ = -1.0 is negative" xc_derivatives(b3lyp(), Val(1), 0.3, -1.0)
    @test_throws "xc: ρ = -1.0 is negative" xc_derivatives(b3lyp(), Val(1), -1.0, 0.02)
    @test_throws "xc: ρβ = -1.0 is negative" xc_derivatives(b3lyp(), Val(1), (0.3, -1.0), (0.02, 0.0, 0.0))
    n = ldexp(1.0, 382)
    @test n > PureXC._gga_density_max(lyp_c(), Float64, Val(1))
    @test_throws "xc: total density" xc_derivatives(b3lyp(), Val(1), n, 0.0)
    @test_throws "xc: total density" energy_density(b3lyp(), n, 0.0)
    @test_throws "xc: σαβ" xc_derivatives(b3lyp(), Val(1), (0.3, 0.1), (0.02, 0.1, 0.01))
    @test !PureXC._inputs_ok(b3lyp(), Val(1), n, 0.0)
    @test !PureXC._inputs_ok(b3lyp(), Val(1), 0.3, -1.0)
    @test PureXC._inputs_ok(b3lyp(), Val(1), 0.3, 0.02)
end

# Review Focus 4: `b3lyp(Float32)` with Float32 inputs is Float32 and evaluates in Float32 up to its
# `_float32_max_order`; at the band points of the Libxc runner below its grid no output at orders
# 0 to 3 is NaN, and an output is infinite only where its exact value exceeds floatmax(Float32).
# Oracle of a non-finite output: the function the call evaluates in 256-bit BigFloat, the XC
# converted exactly (`_with_number_type`) at an order up to `_float32_max_order` and the default
# terms with the Float32 thresholds (`_widened`) above it.
@testitem "b3lyp(Float32) stays Float32" setup = [HybridReference] begin
    using .HybridReference: HybridReference as H
    using Test
    f = b3lyp(Float32)
    k32 = PureXC._float32_max_order(typeof(f))
    for K in 0:k32
        @test PureXC._evaluation_type(f, Float32, Val(K)) === Float32
        r = @inferred xc_derivatives(f, Val(K), 0.3f0, 0.02f0)
        @test r.e isa Float32
        rp = @inferred xc_derivatives(f, Val(K), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
        @test rp.e isa Float32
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
            ok || (bad[] += 1; println("b3lyp(Float32) at ", x, " K = ", K, ": ", name, " = ", g, ", exact ", Float64(e)))
        end
    end
    @test bad[] == 0
end

@testitem "b3lyp allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32)
        f = b3lyp(T)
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

# An XC term of an XC: the array layer checks its terms' inputs, tests their points for a raised
# seed (b3lyp's lyp_c at order 1) and gives the point outputs, restricted and polarized.
@testitem "array layer of an XC with an XC term" begin
    f = XC(((1, b3lyp()), (0.5, lda_x())); exx = 0.1)
    ρ = [0.3 0.2 0.05; 0.1 0.2 1.0e-3]
    σ = [0.02 0.01 0.003; 0.005 -0.002 1.0e-5; 0.01 0.02 1.0e-6]
    r, s = vec(sum(ρ; dims = 1)), [0.04, 0.03, 0.01]
    for K in 0:2
        out = xc_evaluate!(xc_outputs(f, Val(K), ρ, σ), f, Val(K), ρ, σ)
        outr = xc_evaluate!(xc_outputs(f, Val(K), r, s), f, Val(K), r, s)
        for j in axes(ρ, 2)
            p = xc_derivatives(f, Val(K), Tuple(ρ[:, j]), Tuple(σ[:, j]))
            @test all(nm -> isequal(out[nm][:, j], [p[nm]...]), keys(out))
            q = xc_derivatives(f, Val(K), r[j], s[j])
            @test all(nm -> isequal(outr[nm][j], q[nm]), keys(outr))
        end
    end
    @test_throws "xc: " xc_evaluate!(xc_outputs(f, Val(1), ρ, σ), f, Val(1), [0.3 -0.2; 0.1 0.2], σ[:, 1:2])
end

# A term with a `Taylor` parameter is refused by the sum of outputs, which the XC entry points check
# first (`_has_taylor`); each term evaluation refuses it as well. The constructor `XC` converts a
# plain weight to a `Taylor` XC's number type, so a plain weight next to a `Taylor` term comes only
# from the inner constructor; `energy_density` then scales the term's series by the weight.
@testitem "Taylor terms in the sums of an XC" begin
    using PureTaylor
    κ = variable(Val(1), Val(1), Val(1), pbe_x().κ)
    fκ = PureXC.PBEExchange{typeof(κ)}(κ, pbe_x().μ, pbe_x().thresholds)
    @test_throws "xc: xc_derivatives needs a functional" PureXC._term_outputs(PureXC._evaluate_unrounded, fκ, Val(0), 0.3, 0.02)
    @test_throws "xc: xc_derivatives needs a functional" PureXC._term_outputs_flagged(PureXC._evaluate_unrounded_default, fκ, Val(0), 0.3, 0.02)
    terms = ((2.0, fκ),)
    x = PureXC.XC{typeof(κ), typeof(terms), Float64}(terms, 0.0)
    @test energy_density(x, 0.3, 0.02) == energy_density(fκ, 0.3, 0.02) * 2.0
end

# An XC term inside an XC with a `Taylor` weight: the inner XC has no `Taylor` number, so its energy
# density is its `xc_derivatives` value, scaled by the weight; its terms are checked and tested
# like those of the outer XC.
@testitem "an XC term in an XC with a Taylor weight" begin
    using PureTaylor
    w = variable(Val(1), Val(1), Val(1), 0.5)
    inner = b3lyp()
    f = XC(((1, inner), (w, pbe_x())))
    for x in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01)))
        e = energy_density(f, x...)
        @test e isa Taylor
        @test value(e) ≈ energy_density(inner, x...) + 0.5 * energy_density(pbe_x(), x...) rtol = 1.0e-14
    end
    @test_throws "xc: ρ = -1.0 is negative" energy_density(f, -1.0, 0.02)
    # The inner constructor keeps a plain weight next to a `Taylor` term; the series of the term
    # is then scaled by the weight and the plain value of the XC term by its weight.
    κ = variable(Val(1), Val(1), Val(1), pbe_x().κ)
    fκ = PureXC.PBEExchange{typeof(κ)}(κ, pbe_x().μ, pbe_x().thresholds)
    terms = ((2.0, fκ), (0.5, inner))
    g = PureXC.XC{typeof(κ), typeof(terms), Float64}(terms, 0.0)
    @test energy_density(g, 0.3, 0.02) ≈ 2 * energy_density(fκ, 0.3, 0.02) + 0.5 * energy_density(inner, 0.3, 0.02) rtol = 1.0e-14
    nested = XC(((1, inner), (0.5, pbe_x())))
    for x in ((0.3, 0.02), ((0.3, 0.1), (0.02, 0.005, 0.01)))
        @test PureXC._inputs_ok(nested, Val(1), x...)
        @test xc_derivatives(nested, Val(0), x...).e ≈ energy_density(inner, x...) + 0.5 * energy_density(pbe_x(), x...) rtol = 1.0e-14
    end
    @test !PureXC._inputs_ok(nested, Val(1), 0.3, -1.0)
end
