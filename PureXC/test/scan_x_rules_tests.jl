# The PureXC rule of `mgga/mgga_x_scan.md` (section 7), its Float32 paragraph, the limits, the
# parameter domain and the exact zeros of (E6). Values marked (a) are the spec's Libxc 7.0.0 values
# at 1e-6 relative, the accuracy floor; equalities of whole outputs are exact by construction (`==`):
# a raised or lowered input moves the value only, so two points whose inputs agree after the rules
# give the same outputs bit for bit.

# Rules 1 and 2: the total density below n_thr, and a channel at or below n_thr, contribute nothing.
@testitem "scan_x rules 1 and 2" setup = [SCANReference, PerEntry] begin
    using .SCANReference: reldiff, zeros_at, tau_unif
    f = scan_x()
    for m in (0.999, 1.0, 1.001, 1.999, 2.0), K in 0:3
        n = m * 1.0e-15
        @test zeros_at(f, K, n, 0.0, Float64(tau_unif(n)))
    end
    @test reldiff(xc_derivatives(f, Val(0), 2.001e-15, 0.0, Float64(tau_unif(2.001e-15))).e / 2.001e-15, -7.309459666334353e-6) <= 1.0e-6
    σ, τ = (1.0e-3, 0.0, 0.0), (0.01, 1.0e-20)
    rs = [xc_derivatives(f, Val(2), (0.01, nb), σ, τ) for nb in (0.0, 0.5e-15, 1.0e-15)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff(rs[1].e / 0.01, -0.2301600286493425) <= 1.0e-6
    @test iszero(rs[1].vsigma[3]) && iszero(rs[1].vtau[2]) && iszero(rs[1].vrho[2])
    # Just above n_thr the β channel contributes. Libxc's vrho_β = −9.6735e-6 and vsigma_ββ =
    # −4.1221e17 carry its weak-channel error (1.1e-3 relative here); each entry is within 1e-6 of
    # BigFloat.
    r = xc_derivatives(f, Val(1), (0.01, 1.0000001e-15), σ, τ)
    @test !iszero(r.vrho[2]) && !iszero(r.vsigma[3])
    @test PerEntry.entries_ok(f, Val(1), (0.01, 1.0000001e-15), σ, τ)
end

# Rule 3: σ raised to σ_thr² (the square of the reported threshold); rule 4: τ raised to τ_thr (not
# squared). (a) values.
@testitem "scan_x rules 3 and 4 floors" setup = [SCANReference] begin
    using .SCANReference: reldiff, tau_unif
    f = scan_x()
    s2 = 1.0000000000000052e-40
    @test f.thresholds.sigma_floor === s2
    t = Float64(tau_unif(3.0e-15))
    rs = [xc_derivatives(f, Val(2), 3.0e-15, σ, t) for σ in (0.0, 5.0e-41, 1.0e-40)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff((rs[1].e / 3.0e-15, rs[1].vsigma), (-8.358050362054444e-6, -1.230478201368994e17)) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 3.0e-15, 1.5e-40, t) != rs[1]
    ts = [xc_derivatives(f, Val(2), 1.0e-6, 0.0, τ) for τ in (0.0, 5.0e-21, 1.0e-20)]
    @test ts[1] == ts[2] == ts[3]
    @test reldiff((ts[1].e / 1.0e-6, ts[1].vtau), (-0.008670679917295941, 2.9002068072908855)) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 1.0e-6, 0.0, 1.5e-20) != ts[1]
    # Polarized, per channel.
    p = [xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, m * s2), (0.0, 0.5e-20)) for m in (0, 1)]
    @test p[1] == p[2] == xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, s2), (1.0e-20, 1.0e-20))
end

# Rule 5: σ lowered to 8nτ with the raised τ, a value move: the outputs at a capped point equal those
# at (8nτ, τ) bit for bit, so vsigma is the partial at 8nτ; τ is not raised to τ^W. (a) values,
# restricted and polarized.
@testitem "scan_x rule 5 cap" setup = [SCANReference] begin
    using .SCANReference: reldiff
    f = scan_x()
    for (τ, e, vs) in ((0.03, -0.8670679717164037, -0.003608210982586586), (0.0625, -0.8670676101360438, -0.0035879721429441696))
        for K in 0:3
            @test xc_derivatives(f, Val(K), 1.0, 0.5, τ) == xc_derivatives(f, Val(K), 1.0, 8τ, τ)
        end
        r = xc_derivatives(f, Val(1), 1.0, 0.5, τ)
        @test reldiff((r.e, r.vsigma), (e, vs)) <= 1.0e-6
    end
    ρ, g = (0.3, 0.1), (0.02, 0.005, 0.01)
    r = xc_derivatives(f, Val(2), ρ, g, (0.005, 0.005))
    @test r == xc_derivatives(f, Val(2), ρ, (0.012, 0.005, 0.004), (0.005, 0.005))
    @test reldiff(r.e / 0.4, -0.6752502869838732) <= 1.0e-6
    # The ββ channel capped the same way (σ_αβ, which exchange does not read, within its bound).
    h = (0.02, 0.002, 0.01)
    @test xc_derivatives(f, Val(2), ρ, h, (0.005, 0.001)) == xc_derivatives(f, Val(2), ρ, (0.012, 0.002, 0.0008), (0.005, 0.001))
    # The cap acts on the τ raised by rule 4: τ = 0 caps σ at 8n·τ_thr.
    @test xc_derivatives(f, Val(2), 1.0e-3, 1.0e-10, 0.0) == xc_derivatives(f, Val(2), 1.0e-3, (8 * 1.0e-3) * 1.0e-20, 1.0e-20)
    # The plain-number path of the cap (the energy density of a functional whose parameter is a
    # series): its value equals the order-0 output at the capped point within 4 eps.
    k = PureXC.PureTaylor.variable(Val(1), Val(1), Val(1), f.k1)
    fk = PureXC.SCANExchange{typeof(k)}(f.c1, f.c2, f.d, k, f.thresholds, f.tau_threshold)
    e0 = xc_derivatives(f, Val(0), 1.0, 0.5, 0.03).e
    @test abs(PureXC.PureTaylor.value(energy_density(fk, 1.0, 0.5, 0.03)) - e0) <= 4 * eps() * abs(e0)
end

# Rules 7–9 in the helpers: g_x = 1 and the b₄ and b₃ terms 0, each with every derivative `== 0`,
# beyond the cutoff X (a₁p^(−1/4) > X, |b₄|p/μ > X, b₃(1 − α)² > X), and not at the cutoff's near side.
@testitem "scan_x rules 7 to 9 cut every derivative" begin
    using PureXC.PureTaylor: variable, value
    c = PureXC._scan_x_constants(Float64)
    b4 = scan_x().b4
    s(x) = variable(Val(1), Val(4), Val(1), x)
    # g_x: cut for p < (a₁/X)⁴.
    pg = (c.a1 / 200)^4
    @test all(isone, (PureXC._scan_gx(s(pg * 0.999), c.a1, 200.0)).c[1:1]) && all(iszero, PureXC._scan_gx(s(pg * 0.999), c.a1, 200.0).c[2:end])
    g = PureXC._scan_gx(s(pg * 1.001), c.a1, 200.0)
    @test all(!iszero, g.c[2:end])
    @test PureXC._scan_gx(0.0, c.a1, 200.0) === 1.0
    # b₄ term: cut for p > Xμ/|b₄|.
    p4 = 200 * c.μ / abs(b4)
    @test all(iszero, PureXC._scan_b4_term(s(p4 * 1.001), c.μ, b4, 200.0).c)
    @test all(!iszero, PureXC._scan_b4_term(s(p4 * 0.999), c.μ, b4, 200.0).c)
    # b₃ term: cut for |1 − α| > √(X/b₃).
    a3 = sqrt(200 / c.b3)
    for side in (-1, 1)
        @test all(iszero, PureXC._scan_b3_term(s(1 + side * a3 * 1.001), c.b2, c.b3, 200.0).c)
        @test all(!iszero, PureXC._scan_b3_term(s(1 + side * a3 * 0.999), c.b2, c.b3, 200.0).c)
    end
    # Float32 cutoffs at X = 85.
    @test PureXC._scan_cutoff(Float32) === 85.0f0 && PureXC._scan_cutoff(Float64) === 200.0
end

# The exact zeros of (E6): every σ_αβ entry and every entry that mixes the α and β channels is
# `== 0`, orders 1 to 3, Float64 and Float32; every other entry is not zero.
@testitem "scan_x polarized cross entries are zero" begin
    ms(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
    cnt(s, n) = ntuple(i -> count(==(i), s), n)
    for T in (Float64, Float32), K in 1:3
        x = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.1), T(0.05)))
        r = xc_derivatives(scan_x(T), Val(K), x...)
        α_of = Dict{Symbol, Vector{NTuple{7, Int}}}()
        for j in 1:K, a in j:-1:0, b in (j - a):-1:0
            name = Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : "", j - a - b > 0 ? "tau" : "", j - a - b > 1 ? j - a - b : "")
            α_of[name] = [(cnt(ρs, 2)..., cnt(σs, 3)..., cnt(τs, 2)...) for ρs in ms(2, a) for σs in ms(3, b) for τs in ms(2, j - a - b)]
        end
        for name in keys(r)
            name === :e && continue
            for (α, v) in zip(α_of[name], r[name])
                mixed = α[4] > 0 || (α[1] + α[3] + α[6] > 0 && α[2] + α[5] + α[7] > 0)
                @test mixed ? iszero(v) : !iszero(v)
            end
        end
    end
end

# The Float32 paragraph of section 7: n_thr = 1f-15, the σ floor floatmin(Float32), τ_thr = 1f-20;
# the cap never undoes the σ floor; each rule holds in Float32; the cutoffs of rules 6–9 are 85, so
# f_x is zero with every derivative for 0.9922140 < α < 1.0094118 and not just outside.
@testitem "scan_x Float32 thresholds and band" setup = [SCANReference] begin
    using .SCANReference: zeros_at, band, sigma_at, tau_at
    f = scan_x(Float32)
    @test f.thresholds.density === 1.0f-15
    @test f.thresholds.sigma_floor === floatmin(Float32)
    @test f.tau_threshold === 1.0f-20
    @test 8 * big(f.thresholds.density) * big(f.tau_threshold) > big(floatmin(Float32))
    for K in 0:3
        @test zeros_at(f, K, 2.0f-15, 0.0f0, 0.0f0)
        @test xc_derivatives(f, Val(K), 1.0f-3, 0.0f0, 1.0f-10) == xc_derivatives(f, Val(K), 1.0f-3, floatmin(Float32), 1.0f-10)
        @test xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 0.0f0) == xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 1.0f-20)
        τ = 1.0f-4 / (8 * 0.1f0) / 2
        @test xc_derivatives(f, Val(K), 0.1f0, 1.0f-4, τ) == xc_derivatives(f, Val(K), 0.1f0, (8 * 0.1f0) * τ, τ)
    end
    lo, hi = band(85)
    @test Float32(lo) == 0.992214f0 && Float32(hi) ≈ 1.0094118f0
    using PureXC.PureTaylor: variable
    c = PureXC._scan_x_constants(Float32)
    sw(α) = PureXC._scan_switch(variable(Val(1), Val(1), Val(1), α), f.c1, f.c2, f.d, 85.0f0)
    for α in (Float32(lo) * (1 + 4eps(Float32)), 1.0f0, Float32(hi) * (1 - 4eps(Float32)))
        @test all(iszero, sw(α).c)
    end
    for α in (Float32(lo) * (1 - 4eps(Float32)), Float32(hi) * (1 + 4eps(Float32)))
        @test all(!iszero, sw(α).c)
    end
end

# Restricted against polarized at (n/2, n/2, σ/4 ×3, τ/2 ×2): equal within (b) outside the threshold
# bands, 32 eps relative per entry: the two evaluations differ by the roundings of the halved and
# quartered inputs and of the channel constants, each within 9.3 ulp of 256-bit BigFloat at these
# points (vsigma; measured difference at most 15 ulp); and different inside the bands, where the
# restricted rules raise σ to σ_thr² and τ to τ_thr but the polarized rules raise each channel's.
@testitem "scan_x restricted against polarized" begin
    f = scan_x()
    pol(n, σ, τ) = ((n / 2, n / 2), (σ / 4, σ / 4, σ / 4), (τ / 2, τ / 2))
    for (n, σ, τ) in ((0.01, 1.0e-3, 0.05), (1.0, 0.5, 2.0), (1.0, 0.5, 0.3), (100.0, 1.0e4, 2000.0), (1.0e-3, 1.0e-30, 2.5e-20), (3.0e-12, 5.0e-40, 1.0e-10), (0.1, 0.01, 0.05), (10.0, 3.0, 40.0))
        r = xc_derivatives(f, Val(1), n, σ, τ)
        p = xc_derivatives(f, Val(1), pol(n, σ, τ)...)
        @test abs(r.e - p.e) <= 32 * eps() * abs(r.e)
        @test abs(r.vrho - p.vrho[1]) <= 32 * eps() * abs(r.vrho)
        @test abs(r.vsigma - (p.vsigma[1] + p.vsigma[2] / 2 + p.vsigma[3]) / 4) <= 32 * eps() * abs(r.vsigma)
        @test abs(r.vtau - p.vtau[1]) <= 32 * eps() * abs(r.vtau)
    end
    for (n, σ, τ) in ((3.0e-14, 1.0e-30, 1.5e-20), (3.0e-12, 2.0e-40, 1.0e-10))
        @test xc_derivatives(f, Val(0), n, σ, τ).e != xc_derivatives(f, Val(0), pol(n, σ, τ)...).e
    end
end

# The uniform gas (σ = 0, τ = τ_unif, so p = 0 and α = 1): F_x = h_x¹(0) = 1 and e equals lda_x,
# within (b): 4 eps relative per entry; at n = 1, e/n is lda_x's −0.7385587663820224 (spec section 8).
@testitem "scan_x uniform-gas limit" setup = [SCANReference] begin
    using .SCANReference: tau_unif, reldiff
    f, l = scan_x(), lda_x()
    for n in (1.0e-6, 1.0e-2, 1.0, 1.0e3)
        τ = Float64(tau_unif(n))
        r, s = xc_derivatives(f, Val(1), n, 0.0, τ), xc_derivatives(l, Val(1), n)
        @test abs(r.e - s.e) <= 4 * eps() * abs(s.e)
        @test abs(r.vrho - s.vrho) <= 4 * eps() * abs(s.vrho)
    end
    @test reldiff(xc_derivatives(f, Val(0), 1.0, 0.0, Float64(tau_unif(1))).e, -0.7385587663820224) <= 1.0e-6
end

# The parameter domain of section 7: c₁, c₂, d, k₁ > 0 and finite; each condition throws its message.
@testitem "scan_x parameter domain" begin
    d = scan_x()
    t, tt = d.thresholds, d.tau_threshold
    build(c1, c2, d_, k1) = PureXC.SCANExchange{Float64}(c1, c2, d_, k1, t, tt)
    @test build(0.667, 0.8, 1.24, 0.065) isa PureXC.SCANExchange
    @test_throws "xc: SCAN exchange needs c1 > 0" build(0.0, 0.8, 1.24, 0.065)
    @test_throws "xc: SCAN exchange needs c2 > 0" build(0.667, -0.8, 1.24, 0.065)
    @test_throws "xc: SCAN exchange needs d > 0" build(0.667, 0.8, 0.0, 0.065)
    @test_throws "xc: SCAN exchange needs k1 > 0" build(0.667, 0.8, 1.24, -1.0)
    @test_throws "xc: SCAN exchange parameters must be finite" build(Inf, 0.8, 1.24, 0.065)
    @test_throws "xc: SCAN exchange parameters must be finite" build(0.667, 0.8, 1.24, NaN)
end

# Near full polarization (section 7, Libxc behavior): each channel is evaluated from its own inputs,
# so the minority channel's entries are within 1e-6 of BigFloat (`PerEntry.entries_ok`).
@testitem "scan_x near full polarization" setup = [SCANReference, PerEntry] begin
    using .PerEntry: entries_ok
    f = scan_x()
    na, σa, τa = 0.01, 1.0e-3, 0.05
    for nb in (1.0000001e-15, 1.0e-14, 1.0e-12, 1.0e-10, 1.0e-8, 1.0e-6), K in 0:2
        σb = Float64(big(σa) * (big(nb) / big(na))^(big(8) / 3))
        τb = 2 * σb / (8 * nb)
        @test entries_ok(f, Val(K), (na, nb), (σa, 0.0, σb), (τa, τb))
    end
end

# The domain: n_max of the meta-GGA family and s²_max of `_scan_x_s2_max` per channel above n_thr,
# of σ after rules 3–5 (a σ that the cap lowers is accepted); `_inputs_ok` agrees with
# `_check_inputs` at each point; α has no limit (τ up to floatmax).
@testitem "scan_x domain limits" setup = [SCANReference] begin
    using .SCANReference: sigma_at, channel_sigma
    for T in (Float32, Float64), K in 0:4
        f = scan_x(T)
        n = PureXC._mgga_density_max(f, T, Val(K))
        @test PureXC._inputs_ok(f, Val(K), n, zero(T), one(T))
        @test !PureXC._inputs_ok(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: scan_x: total density" xc_derivatives(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: scan_x: total density" xc_derivatives(f, Val(K), (n, n), (zero(T), zero(T), zero(T)), (one(T), one(T)))
        @test PureXC._inputs_ok(f, Val(K), one(T), one(T), floatmax(T))
        m = big(PureXC._scan_x_s2_max(T, Val(K)))
        x = T(0.01)
        for (s2, inside) in ((m * (1 - big(2.0)^-10), true), (2 * m, false))
            σ = T(sigma_at(x, sqrt(s2)))
            isfinite(σ) || continue
            τ = 2 * σ / (8 * x)
            @test PureXC._inputs_ok(f, Val(K), x, σ, τ) == inside
            inside ? (@test isnothing(PureXC._check_inputs(f, Val(K), x, σ, τ))) :
                (@test_throws "xc: scan_x: reduced gradient s²" xc_derivatives(f, Val(K), x, σ, τ))
            # The cap lowers σ to 8nτ: with τ = τ^W/4 the capped s² is a quarter of the input's.
            inside || @test PureXC._inputs_ok(f, Val(K), x, σ, τ / 8)
            ρp, σp = (x / 2, x / 2), (T(channel_sigma(x / 2, sqrt(s2))), zero(T), zero(T))
            isfinite(σp[1]) || continue
            τp = (2 * σp[1] / (8 * ρp[1]), one(T))
            @test PureXC._inputs_ok(f, Val(K), ρp, σp, τp) == inside
            inside || @test_throws "xc: scan_x: reduced gradient s²_α" xc_derivatives(f, Val(K), ρp, σp, τp)
            ρq, σq, τq = reverse(ρp), (zero(T), zero(T), σp[1]), reverse(τp)
            @test PureXC._inputs_ok(f, Val(K), ρq, σq, τq) == inside
            inside || @test_throws "xc: scan_x: reduced gradient s²_β" xc_derivatives(f, Val(K), ρq, σq, τq)
        end
        # A channel at or below n_thr is not limited.
        t = f.thresholds.density
        @test PureXC._inputs_ok(f, Val(K), 2t, floatmax(T), floatmax(T))
        @test PureXC._inputs_ok(f, Val(K), (t, one(T)), (floatmax(T), zero(T), one(T)), (floatmax(T), one(T)))
    end
end

# The comparisons of rules 8 and 9 keep the term at the cutoff itself: at |b₄|p/μ == X and at
# b₃(1 − α)² == X (α = 21 and α = −19, Float64) the term is the nonzero b₄p²e^(−X) or b₂(1 − α)e^(−X).
# (The comparisons of rule 7 and of the switching function have no input at which their quantity
# rounds to X exactly.)
@testitem "scan_x rules 8 and 9 at the cutoff" begin
    for T in (Float64, Float32)
        c = PureXC._scan_x_constants(T)
        b4 = scan_x(T).b4
        X = PureXC._scan_cutoff(T)
        r = abs(b4) / c.μ
        ps = [nextfloat(X / r, k) for k in -200:200]
        i = findfirst(p -> r * p == X, ps)
        @test !isnothing(i)
        p = ps[i]
        @test !iszero(PureXC._scan_b4_term(p, c.μ, b4, X)) && iszero(PureXC._scan_b4_term(nextfloat(p, 2), c.μ, b4, X))
        T === Float64 || continue
        a = 21.0
        @test (c.b3 * (1 - a)) * (1 - a) == X == (c.b3 * (a - 1)) * (a - 1)
        @test !iszero(PureXC._scan_b3_term(a, c.b2, c.b3, X)) && !iszero(PureXC._scan_b3_term(2 - a, c.b2, c.b3, X))
        @test iszero(PureXC._scan_b3_term(nextfloat(a), c.b2, c.b3, X))
    end
end

# The forms that keep entries accurate at extremes, each at a point where the plain form fails:
# α from fma(8n, τ, −σ) at τ − τ^W = 1e-18·τ (the plain τ − σ/(8n) puts α on the wrong side of the
# band and e 26% off); h_x¹ − 1 = k₁ − k₁²/(k₁ + y) at y ≫ k₁ in Float32 (y/(k₁ + y) loses vtau to
# cancellation); n^(−4/3) twice in Float32 at n near n_thr (n^(−8/3) overflows); g_x = −expm1(−x)
# within 1 eps of BigFloat at p = 1e8, 1e12 and 1e16 (1 − exp(−x) is 1.5, 17 and 184 eps off
# there); and b₄ < 0 (k₁ = 0.2), where the exponential of the b₄ term must decay with |b₄|.
@testitem "scan_x accurate forms" setup = [PerEntry] begin
    using .PerEntry: entries_ok
    for K in 0:1
        @test entries_ok(scan_x(), Val(K), 4.867217739956687e-15, 1.2897800643158625e-9, 33124.161821640126)
    end
    q = ((1.5886564f0, 6.3546257f0), (20882.09f0, 132593.02f0, 841913.1f0), (1652.9698f0, 16660.893f0))
    @test entries_ok(scan_x(Float32), Val(1), q...)
    @test entries_ok(scan_x(Float32), Val(1), 2.5f-15, 0.0f0, 0.0f0)
    c = PureXC._scan_x_constants(Float64)
    for p in (1.0e8, 1.0e12, 1.0e16)
        g = PureXC._scan_gx(p, c.a1, 200.0)
        gb = setprecision(() -> -expm1(-big(c.a1) * big(p)^(-big(1) / 4)), BigFloat, 256)
        @test abs(g - gb) <= eps() * gb
    end
    f0 = scan_x()
    f = PureXC.SCANExchange{Float64}(f0.c1, f0.c2, f0.d, 0.2, f0.thresholds, f0.tau_threshold)
    @test f.b4 < 0
    t = PureXC._scan_b4_term(50.0, c.μ, f.b4, 200.0)
    tb = setprecision(() -> big(f.b4) * big(50.0)^2 * exp(-abs(big(f.b4)) * 50 / big(c.μ)), BigFloat, 256)
    @test abs(t - tb) <= 8 * eps() * abs(tb)
end
