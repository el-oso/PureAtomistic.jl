# The PureXC rule of `mgga/mgga_x_tpss.md` (section 7), its Float32 paragraph, the limits, the
# parameter domain and the exact zeros of (E5). Values marked (a) are the spec's Libxc 7.0.0 values
# at 1e-6 relative, the accuracy floor; equalities of whole outputs are exact by construction (`==`):
# a raised or lowered input moves the value only, so two points whose inputs agree after the rules
# give the same outputs bit for bit.

# Rules 1 and 2: the total density below n_thr, and a channel at or below n_thr, contribute nothing.
@testitem "tpss_x rules 1 and 2" setup = [TPSSReference] begin
    using .TPSSReference: reldiff, zeros_at
    f = tpss_x()
    for m in (0.999, 1.0, 1.5, 1.999, 2.0), K in 0:3
        @test zeros_at(f, K, m * 1.0e-15, 0.0, 0.0)
    end
    @test reldiff(xc_derivatives(f, Val(0), 2.001e-15, 0.0, 0.0).e / 2.001e-15, -9.632083348323433e-6) <= 1.0e-6
    σ, τ = (1.0e-3, 0.0, 0.0), (0.05, 0.0)
    rs = [xc_derivatives(f, Val(2), (0.01, nb), σ, τ) for nb in (0.0, 0.5e-15, 1.0e-15)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff(rs[1].e / 0.01, -0.26424329883707526) <= 1.0e-6
    @test iszero(rs[1].vsigma[3]) && iszero(rs[1].vtau[2])
    # Just above n_thr the β channel contributes: vsigma_ββ is the formula's −1.0239206201945808e16
    # (the spec's BigFloat value; Libxc's −1.0228e16 carries its weak-channel error).
    r = xc_derivatives(f, Val(1), (0.01, 1.0000001e-15), σ, τ)
    @test reldiff(r.vsigma[3], -1.0239206201945808e16) <= 1.0e-6
end

# Rule 3: σ raised to σ_thr² (the square of the reported threshold) and τ to τ_thr (not squared).
@testitem "tpss_x rule 3 floors" setup = [TPSSReference] begin
    using .TPSSReference: reldiff
    f = tpss_x()
    s2 = 1.0000000000000052e-40
    @test f.thresholds.sigma_floor === s2
    rs = [xc_derivatives(f, Val(2), 3.0e-12, m * s2, 1.0e-10) for m in (0, 0.5, 1)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff(rs[1].e / 3.0e-12, -0.00011023769619322469) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 3.0e-12, 1.5 * s2, 1.0e-10) != rs[1]
    ts = [xc_derivatives(f, Val(2), 1.0e-3, 1.0e-30, t) for t in (0.0, 0.5e-20, 1.0e-20)]
    @test ts[1] == ts[2] == ts[3]
    @test reldiff(ts[1].e / 1.0e-3, -0.07491494070785416) <= 1.0e-6
    @test reldiff(ts[1].vtau, 3.0646461202345127e6) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 1.0e-3, 1.0e-30, 1.5e-20) != ts[1]
    # Polarized, per channel.
    p = [xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, m * s2), (0.0, 0.5e-20)) for m in (0, 1)]
    @test p[1] == p[2] == xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, s2), (1.0e-20, 1.0e-20))
end

# Rule 4: σ lowered to 8nτ with the raised τ, a value move: the outputs at a capped
# point equal those at (8nτ, τ) bit for bit, so vsigma is the partial at 8nτ and vtau has no
# contribution through the cap; τ is not raised to τ^W. Restricted (a) values, and polarized per
# channel.
@testitem "tpss_x rule 4 cap" setup = [TPSSReference] begin
    using .TPSSReference: reldiff
    f = tpss_x()
    n, σ = 0.1, 1.0e-3
    τ = σ / (8n) / 2
    for K in 0:3
        @test xc_derivatives(f, Val(K), n, σ, τ) == xc_derivatives(f, Val(K), n, (8n) * τ, τ)
    end
    r = xc_derivatives(f, Val(1), n, σ, τ)
    @test reldiff((r.e / n, r.vsigma, r.vtau), (-0.38841125012977806, -12.004725165571973, 9.596941188373407)) <= 1.0e-6
    @test !iszero(r.vsigma)
    @test reldiff(xc_derivatives(f, Val(0), n, σ, σ / (8n)).e / n, -0.3884521654626747) <= 1.0e-6
    ρ, g = (0.1, 0.05), (1.0e-3, 0.0, 1.0e-3)
    τa = g[1] / (8 * ρ[1]) / 2
    τb = 2 * g[3] / (8 * ρ[2])
    for K in 0:3
        @test xc_derivatives(f, Val(K), ρ, g, (τa, τb)) == xc_derivatives(f, Val(K), ρ, ((8 * ρ[1]) * τa, 0.0, g[3]), (τa, τb))
    end
    # The cap acts on the τ raised by rule 3: τ = 0 caps σ at 8n·τ_thr.
    @test xc_derivatives(f, Val(2), 1.0e-3, 1.0e-10, 0.0) == xc_derivatives(f, Val(2), 1.0e-3, (8 * 1.0e-3) * 1.0e-20, 1.0e-20)
    # The plain-number path of the cap (the energy density of a functional whose parameter is a
    # series): its value equals the order-0 output at the capped point within 4 eps (measured equal).
    μ = PureXC.PureTaylor.variable(Val(1), Val(1), Val(1), f.μ)
    fμ = PureXC.TPSSExchange{typeof(μ)}(f.κ, μ, f.c, f.e, f.b, f.thresholds, f.tau_threshold)
    e0 = xc_derivatives(f, Val(0), n, σ, τ).e
    @test abs(PureXC.PureTaylor.value(energy_density(fμ, n, σ, τ)) - e0) <= 4 * eps() * abs(e0)
end

# Form 2 at the σ floor: restricted n = 0.1, α = 0.5, v2sigma2 at s = 0 (σ at
# σ_thr²), 1e-10, 1e-8 and 1e-6 equals the exact −7.651333928229437 within 1e-6 (the spec's 256-bit
# values; Libxc gives −7.23e22 at s = 0).
@testitem "tpss_x v2sigma2 at small s" setup = [TPSSReference] begin
    using .TPSSReference: sigma_at, tau_at, reldiff
    f = tpss_x()
    n = 0.1
    for (s, want) in ((0, -7.651333928229437), (1.0e-10, -7.651333928229437), (1.0e-8, -7.651333928229476), (1.0e-6, -7.651333928617563))
        σ = iszero(s) ? f.thresholds.sigma_floor : Float64(sigma_at(n, s))
        τ = Float64(tau_at(n, iszero(s) ? 0 : sigma_at(n, s), 0.5))
        @test reldiff(xc_derivatives(f, Val(2), n, σ, τ).v2sigma2, want) <= 1.0e-6
    end
end

# The exact zeros of (E5): every σ_αβ entry and every entry that mixes the α and β
# channels is `== 0`, orders 1 to 3, Float64 and Float32.
@testitem "tpss_x polarized cross entries are zero" begin
    for T in (Float64, Float32), K in 1:3
        x = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.1), T(0.05)))
        r = xc_derivatives(tpss_x(T), Val(K), x...)
        lay = PureXC.PureTaylor.multi_indices(Val(7), Val(K))
        d = collect(Iterators.flatten(map(v -> v isa Tuple ? v : (v,), values(r))))
        # The entries in output order, matched to their multi-indices through the layout of
        # `_outputs`: an entry is zero exactly when its index involves σ_αβ or both channels.
        ref = xc_derivatives(tpss_x(T), Val(K), x...)
        names = keys(ref)
        α_of = Dict{Symbol, Vector{NTuple{7, Int}}}()
        ms(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
        cnt(s, n) = ntuple(i -> count(==(i), s), n)
        for j in 1:K, a in j:-1:0, b in (j - a):-1:0
            name = Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : "", j - a - b > 0 ? "tau" : "", j - a - b > 1 ? j - a - b : "")
            α_of[name] = [(cnt(ρs, 2)..., cnt(σs, 3)..., cnt(τs, 2)...) for ρs in ms(2, a) for σs in ms(3, b) for τs in ms(2, j - a - b)]
        end
        for name in names
            name === :e && continue
            for (α, v) in zip(α_of[name], r[name])
                mixed = α[4] > 0 || (α[1] + α[3] + α[6] > 0 && α[2] + α[5] + α[7] > 0)
                mixed && @test iszero(v)
                mixed || @test !iszero(v)
            end
        end
    end
end

# The Float32 paragraph of section 7: n_thr = 1f-15, the σ floor floatmin(Float32) (σ_thr² is
# subnormal), τ_thr = 1f-20 (normal, not squared); the cap never undoes the σ floor
# (8·n_thr·τ_thr > floatmin(Float32)); each rule holds in Float32; and order 2 overflows only where
# the exact value is beyond floatmax(Float32), to the infinity of its sign.
@testitem "tpss_x Float32 thresholds and range" setup = [TPSSReference, PerEntry] begin
    using .TPSSReference: zeros_at, sigma_at, tau_at
    using .PerEntry: exact_entry
    f = tpss_x(Float32)
    @test f.thresholds.density === 1.0f-15
    @test f.thresholds.sigma_floor === floatmin(Float32)
    @test f.tau_threshold === 1.0f-20 && 1.0f-20 >= floatmin(Float32)
    @test 8 * big(f.thresholds.density) * big(f.tau_threshold) > big(floatmin(Float32))
    for K in 0:3
        @test zeros_at(f, K, 2.0f-15, 0.0f0, 0.0f0)
        @test xc_derivatives(f, Val(K), 1.0f-3, 0.0f0, 1.0f-10) == xc_derivatives(f, Val(K), 1.0f-3, floatmin(Float32), 1.0f-10)
        @test xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 0.0f0) == xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 1.0f-20)
        τ = 1.0f-4 / (8 * 0.1f0) / 2
        @test xc_derivatives(f, Val(K), 0.1f0, 1.0f-4, τ) == xc_derivatives(f, Val(K), 0.1f0, (8 * 0.1f0) * τ, τ)
    end
    # Orders 0 and 1 stay finite over the surveyed range; at order 2, (b) τ at its floor with σ at
    # the floor gives v2sigma2 beyond floatmax(Float32) at n = 1e-6 (2.42e41 exact).
    for n in (1.0f-14, 1.0f-6, 1.0f0, 1.0f4), K in (0, 1)
        @test all(v -> all(isfinite, v isa Tuple ? v : (v,)), values(xc_derivatives(f, Val(K), n, 0.0f0, 0.0f0)))
    end
    x = (1.0f-6, 0.0f0, 0.0f0)
    w = exact_entry(f, Val(2), x, :v2sigma2)
    @test abs(w) > floatmax(Float32)
    @test xc_derivatives(f, Val(2), x...).v2sigma2 === copysign(Inf32, Float32(sign(w)))
    @test isfinite(xc_derivatives(f, Val(2), 1.0f0, 0.0f0, 0.0f0).v2sigma2)
    # p = σ·((q·c)·q), q = n^(−4/3): (q·c)·q is normal and finite in Float32 from n_thr to the
    # largest accepted density, for both constants c, so that σ near floatmax(Float32), where σ·q
    # overflows, still gives p (at most s²_max).
    k = PureXC._tpss_x_constants(Float32)
    for n in (f.thresholds.density, PureXC._mgga_density_max(f, Float32, Val(0))), c in (k[6], k[7])
        q = inv(n * cbrt(n))
        @test floatmin(Float32) <= (q * c) * q < floatmax(Float32)
    end
    x = ((0.5f0, 0.0f0), (1.7014118f38, 0.0f0, 0.0f0), (4.2535296f37, 0.0f0))
    @test !isfinite(1.7014118f38 * inv(0.5f0 * cbrt(0.5f0)))
    w = exact_entry(f, Val(0), x, :e)
    @test abs(xc_derivatives(f, Val(0), x...).e - w) <= 4 * eps(Float32) * abs(w)
end

# Restricted against polarized at (n/2, n/2, σ/4 ×3, τ/2 ×2): equal within (b) (4 eps relative
# per entry, measured at most 1.5 eps: the two evaluations differ by the roundings of the halved
# and quartered inputs and of the channel constants) outside the threshold bands, and
# different inside them, where the restricted rules raise σ to σ_thr² and τ to τ_thr but the
# polarized rules raise each channel's (spec section 4, after (E5)).
@testitem "tpss_x restricted against polarized" setup = [TPSSReference] begin
    using .TPSSReference: flat
    f = tpss_x()
    pol(n, σ, τ) = ((n / 2, n / 2), (σ / 4, σ / 4, σ / 4), (τ / 2, τ / 2))
    # The derivative in n of the restricted form is that in each channel density, and so on, so the
    # polarized entries summed over the channels of each variable give the restricted ones at order 1.
    for (n, σ, τ) in ((0.01, 1.0e-3, 0.05), (1.0, 0.5, 0.3), (100.0, 1.0e4, 200.0), (1.0e-3, 1.0e-30, 2.5e-20), (3.0e-12, 5.0e-40, 1.0e-10))
        r = xc_derivatives(f, Val(1), n, σ, τ)
        p = xc_derivatives(f, Val(1), pol(n, σ, τ)...)
        @test abs(r.e - p.e) <= 4 * eps() * abs(r.e)
        @test abs(r.vrho - p.vrho[1]) <= 4 * eps() * abs(r.vrho)
        @test abs(r.vsigma - (p.vsigma[1] + p.vsigma[2] / 2 + p.vsigma[3]) / 4) <= 4 * eps() * abs(r.vsigma)
        @test abs(r.vtau - p.vtau[1]) <= 4 * eps() * abs(r.vtau)
    end
    for (n, σ, τ) in ((1.0e-3, 1.0e-30, 1.5e-20), (3.0e-12, 2.0e-40, 1.0e-10))
        @test xc_derivatives(f, Val(0), n, σ, τ).e != xc_derivatives(f, Val(0), pol(n, σ, τ)...).e
    end
end

# The uniform gas (σ = 0, τ = τ_unif, so p = 0, z = 0, α = 1): x = 0 and e equals lda_x, within (b):
# 4 eps relative per entry, measured at most 0.81 eps (σ = 0 is raised to σ_thr², whose p is below
# 1e-40 at these densities; the two evaluations round differently).
@testitem "tpss_x uniform-gas limit" setup = [TPSSReference] begin
    using .TPSSReference: tau_at
    f, l = tpss_x(), lda_x()
    for n in (1.0e-6, 1.0e-2, 1.0, 1.0e3)
        τ = Float64(tau_at(n, 0, 1))
        r, s = xc_derivatives(f, Val(1), n, 0.0, τ), xc_derivatives(l, Val(1), n)
        @test abs(r.e - s.e) <= 4 * eps() * abs(s.e)
        @test abs(r.vrho - s.vrho) <= 4 * eps() * abs(s.vrho)
    end
end

# The parameter domain of section 7: each condition throws its message, and the defaults and revTPSS's
# set are accepted.
@testitem "tpss_x parameter domain" begin
    d = tpss_x()
    t, tt = d.thresholds, d.tau_threshold
    build(κ, μ, c, e, b) = PureXC.TPSSExchange{Float64}(κ, μ, c, e, b, t, tt)
    @test build(0.804, 0.14, 1.59096, 2.1677, 0.4) isa PureXC.TPSSExchange
    @test_throws "xc: TPSS exchange needs κ > 0" build(0.0, 0.21951, 1.59096, 1.537, 0.4)
    @test_throws "xc: TPSS exchange needs μ > 0" build(0.804, -0.1, 1.59096, 1.537, 0.4)
    @test_throws "xc: TPSS exchange needs c ≥ 0" build(0.804, 0.21951, -1.0, 1.537, 0.4)
    @test_throws "xc: TPSS exchange needs 0 ≤ b < 4" build(0.804, 0.21951, 1.59096, 1.537, 4.0)
    @test_throws "xc: TPSS exchange needs 0 ≤ b < 4" build(0.804, 0.21951, 1.59096, 1.537, -0.1)
    @test_throws "xc: TPSS exchange needs e ≥ (73/320)²" build(0.804, 0.21951, 1.59096, 0.05, 0.4)
    @test build(0.804, 0.21951, 1.59096, (73 / 320)^2, 0.4) isa PureXC.TPSSExchange
    # (P2) with a small κ: 73/1296 − 100/(6561κ) > 0 for κ > 0.2706; at κ = 100 and μ = 1e-4 its
    # square exceeds (40/81)eμ.
    @test_throws "xc: TPSS exchange needs [max(0, 73/1296 − 100/(6561κ))]²" build(100.0, 1.0e-4, 1.59096, 1.537, 0.4)
    @test_throws "xc: TPSS exchange parameters must be finite" build(Inf, 0.21951, 1.59096, 1.537, 0.4)
    @test_throws "xc: TPSS exchange parameters must be finite" build(0.804, NaN, 1.59096, 1.537, 0.4)
end

# Near full polarization (section 7, Libxc behavior): each channel is evaluated from its own inputs
# (form 4), so the minority channel's entries are within 1e-6 of BigFloat (`PerEntry.entries_ok`),
# where Libxc's lose up to eps·n/(2n_β).
@testitem "tpss_x near full polarization" setup = [TPSSReference, PerEntry] begin
    using .PerEntry: entries_ok
    f = tpss_x()
    na, σa, τa = 0.01, 1.0e-3, 0.05
    for nb in (1.0000001e-15, 1.0e-14, 1.0e-12, 1.0e-10, 1.0e-8, 1.0e-6), K in 0:2
        σb = Float64(big(σa) * (big(nb) / big(na))^(big(8) / 3))
        τb = 2 * σb / (8 * nb)
        @test entries_ok(f, Val(K), (na, nb), (σa, 0.0, σb), (τa, τb))
    end
end

# The domain: n_max of the meta-GGA family and s²_max of `_tpss_x_s2_max` per channel above n_thr,
# of σ after rules 3 and 4 (a σ that the cap lowers is accepted); `_inputs_ok` agrees with
# `_check_inputs` at each point.
@testitem "tpss_x domain limits" setup = [TPSSReference] begin
    using .TPSSReference: sigma_at, channel_sigma
    for T in (Float32, Float64), K in (0, 2, 6, 10)
        f = tpss_x(T)
        n = PureXC._mgga_density_max(f, T, Val(K))
        @test PureXC._inputs_ok(f, Val(K), n, zero(T), one(T))
        @test !PureXC._inputs_ok(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: total density" xc_derivatives(f, Val(K), nextfloat(n), zero(T), one(T))
        m = big(PureXC._tpss_x_s2_max(T, Val(K)))
        x = T(0.01)
        for (s2, inside) in ((m * (1 - big(2.0)^-10), true), (2 * m, false))
            σ = T(sigma_at(x, sqrt(s2)))
            isfinite(σ) || continue
            τ = 2 * σ / (8 * x)
            @test PureXC._inputs_ok(f, Val(K), x, σ, τ) == inside
            inside ? (@test isnothing(PureXC._check_inputs(f, Val(K), x, σ, τ))) :
                (@test_throws "xc: reduced gradient s²" xc_derivatives(f, Val(K), x, σ, τ))
            # The cap lowers σ to 8nτ: with τ = τ^W/4 the capped s² is a quarter of the input's.
            inside || @test PureXC._inputs_ok(f, Val(K), x, σ, τ / 8)
            ρp, σp = (x / 2, x / 2), (T(channel_sigma(x / 2, sqrt(s2))), zero(T), zero(T))
            isfinite(σp[1]) || continue
            τp = (2 * σp[1] / (8 * ρp[1]), one(T))
            @test PureXC._inputs_ok(f, Val(K), ρp, σp, τp) == inside
            inside || @test_throws "xc: reduced gradient s²_α" xc_derivatives(f, Val(K), ρp, σp, τp)
            # The same in the β channel.
            ρq, σq, τq = reverse(ρp), (zero(T), zero(T), σp[1]), reverse(τp)
            @test PureXC._inputs_ok(f, Val(K), ρq, σq, τq) == inside
            inside || @test_throws "xc: reduced gradient s²_β" xc_derivatives(f, Val(K), ρq, σq, τq)
        end
        # A channel at or below n_thr is not limited.
        t = f.thresholds.density
        @test PureXC._inputs_ok(f, Val(K), 2t, floatmax(T), floatmax(T))
        @test PureXC._inputs_ok(f, Val(K), (t, one(T)), (floatmax(T), zero(T), one(T)), (floatmax(T), one(T)))
    end
end
