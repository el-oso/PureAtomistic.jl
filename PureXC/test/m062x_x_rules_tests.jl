# The exchange rule of the M06 spec (section 7) for `m062x_x`, its Float32 paragraph, the limits, the
# parameter domain and the exact zeros of (X6). Values marked (a) are the Libxc 7.0.0 values of
# `hyb/hyb_mgga_x_m06_2x.md` section 7 at 1e-6 relative, the accuracy floor; equalities of whole outputs
# are exact by construction (`==`): a raised or lowered input moves the value only, so two points
# whose inputs agree after the rules give the same outputs bit for bit.

# Rules 1 and 2: the restricted density at or below 2n_thr, and a channel at or below n_thr,
# contribute nothing; just above, the channel is evaluated. (a) values.
@testitem "m062x_x rules 1 and 2" setup = [M06Reference, PerEntry] begin
    using .M06Reference: reldiff, zeros_at, tau_lsda
    f = m062x_x()
    for m in (0.999, 1.0, 1.001, 1.999, 2.0), K in 0:3
        n = m * 1.0e-15
        @test zeros_at(f, K, n, 0.0, Float64(tau_lsda(n)))
    end
    @test reldiff(xc_derivatives(f, Val(0), 2.001e-15, 0.0, Float64(tau_lsda(2.001e-15))).e / 2.001e-15, -1.5580534092755587e-5) <= 1.0e-6
    σ, τ = (1.0e-3, 0.0, 0.0), (0.05, 0.0)
    rs = [xc_derivatives(f, Val(2), (0.01, nb), σ, τ) for nb in (0.0, 5.0e-16, 1.0e-15)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff(rs[1].e / 0.01, -0.2451564291467865) <= 1.0e-6
    for name in (:vrho, :vtau), K in 1:3
        @test xc_derivatives(f, Val(K), (0.01, 1.0e-15), σ, τ)[name][2] === 0.0
    end
    r = rs[1]
    @test r.vsigma[3] === 0.0 && r.v2rho2[2] === r.v2rho2[3] === 0.0 && r.v2tau2[3] === 0.0
    # Just above n_thr the β channel contributes (Libxc: vrho_β = -2.0667904462550384e-5, vsigma_ββ =
    # -5.570725711219093e17 at 1.0000001e-15); each entry within 1e-6 of BigFloat.
    p = xc_derivatives(f, Val(1), (0.01, 1.0000001e-15), σ, τ)
    @test !iszero(p.vrho[2]) && !iszero(p.vtau[2])
    @test PerEntry.entries_ok(f, Val(2), (0.01, 1.0000001e-15), σ, τ)
end

# Rule 3: τ raised to τ_thr (not squared) and σ to the floor σ_thr·σ_thr. (a) values.
@testitem "m062x_x rule 3 floors" setup = [M06Reference] begin
    using .M06Reference: reldiff
    f = m062x_x()
    s2 = 1.0000000000000052e-40
    @test f.thresholds.sigma_floor === s2
    @test f.tau_threshold === 1.0e-20
    rs = [xc_derivatives(f, Val(2), 3.0e-15, σ, 0.0) for σ in (0.0, 0.5 * s2, s2)]
    @test rs[1] == rs[2] == rs[3]
    @test reldiff(rs[1].e / 3.0e-15, -1.77917386589529e-5) <= 1.0e-6
    @test reldiff(xc_derivatives(f, Val(0), 3.0e-15, 3.0e-40, 0.0).e / 3.0e-15, -1.7802617620385075e-5) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 3.0e-15, 1.5 * s2, 0.0) != rs[1]
    ts = [xc_derivatives(f, Val(2), 0.01, 0.0, τ) for τ in (0.0, 0.5e-20, 1.0e-20)]
    @test ts[1] == ts[2] == ts[3]
    @test reldiff((ts[1].e / 0.01, ts[1].vtau), (-0.16625805507595134, 44.55052017205006)) <= 1.0e-6
    @test xc_derivatives(f, Val(2), 0.01, 0.0, 1.5e-20) != ts[1]
    # Polarized, per channel.
    p = [xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, m * s2), (0.0, 0.5e-20)) for m in (0, 1)]
    @test p[1] == p[2] == xc_derivatives(f, Val(2), (1.0e-3, 2.0e-3), (1.0e-30, 0.0, s2), (1.0e-20, 1.0e-20))
end

# Rule 4: σ lowered to 8nτ with the raised τ, a value move: the outputs at a capped point equal those
# at (8nτ, τ) bit for bit, so vsigma is the partial at 8nτ; τ is not raised to τ^W. At n = 0.3,
# τ = τ^W/2 the capped outputs are (a) values.
@testitem "m062x_x rule 4 cap" setup = [M06Reference] begin
    using .M06Reference: reldiff
    f = m062x_x()
    τ = 0.02 / (8 * 0.3) / 2
    want = (-0.3576131015280839, -0.015176946174038562, 8.98516500590323)
    for K in 0:3
        @test xc_derivatives(f, Val(K), 0.3, 0.02, τ) == xc_derivatives(f, Val(K), 0.3, (8 * 0.3) * τ, τ)
    end
    r = xc_derivatives(f, Val(1), 0.3, 0.02, τ)
    @test reldiff((r.e / 0.3, r.vsigma, r.vtau), want) <= 1.0e-6
    ρ, g = (0.3, 0.1), (0.02, 0.005, 0.01)
    @test xc_derivatives(f, Val(2), ρ, g, (0.005, 0.2)) == xc_derivatives(f, Val(2), ρ, ((8 * 0.3) * 0.005, 0.005, 0.01), (0.005, 0.2))
    @test xc_derivatives(f, Val(2), ρ, (0.02, 0.0, 0.01), (0.5, 0.001)) == xc_derivatives(f, Val(2), ρ, (0.02, 0.0, (8 * 0.1) * 0.001), (0.5, 0.001))
    # The cap acts on the τ raised by rule 3: τ = 0 caps σ at 8n·τ_thr.
    @test xc_derivatives(f, Val(2), 1.0e-3, 1.0e-10, 0.0) == xc_derivatives(f, Val(2), 1.0e-3, (8 * 1.0e-3) * 1.0e-20, 1.0e-20)
end

# Exact zeros of (X6): every σ_αβ entry and every entry that mixes the α and β channels is `== 0`,
# orders 1 to 3, Float64 and Float32; every other entry is not zero.
@testitem "m062x_x polarized cross entries are zero" begin
    ms(n, m) = iszero(m) ? [()] : [(i, r...) for i in 1:n for r in ms(n, m - 1) if isempty(r) || r[1] >= i]
    cnt(s, n) = ntuple(i -> count(==(i), s), n)
    for T in (Float64, Float32), K in 1:3
        x = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.5), T(0.2)))
        r = xc_derivatives(m062x_x(T), Val(K), x...)
        α_of = Dict{Symbol, Vector{NTuple{7, Int}}}()
        for j in 1:K, a in j:-1:0, b in (j - a):-1:0
            name = Symbol("v", j > 1 ? j : "", a > 0 ? "rho" : "", a > 1 ? a : "", b > 0 ? "sigma" : "", b > 1 ? b : "", j - a - b > 0 ? "tau" : "", j - a - b > 1 ? j - a - b : "")
            α_of[name] = [(cnt(ρs, 2)..., cnt(σs, 3)..., cnt(τs, 2)...) for ρs in ms(2, a) for σs in ms(3, b) for τs in ms(2, j - a - b)]
        end
        for name in keys(r)
            name === :e && continue
            for (α, v) in zip(α_of[name], r[name])
                mixed = α[4] > 0 || (α[1] + α[3] + α[6] > 0 && α[2] + α[5] + α[7] > 0)
                @test mixed ? v === zero(T) : !iszero(v)
            end
        end
    end
end

# Libxc's ζ-threshold band (`hyb/hyb_mgga_x_m06_2x.md` section 7): at (1000, 0), σ = (100, 0, 0),
# τ = (500, 0) Libxc gives vrho_β = −12.467372959617952; rule 2 makes every β entry `== 0`, and zk
# and the α entries are within 1e-6 of BigFloat.
@testitem "m062x_x fully polarized above the ζ band" setup = [M06Reference, PerEntry] begin
    using .M06Reference: flat
    f = m062x_x()
    x = ((1000.0, 0.0), (100.0, 0.0, 0.0), (500.0, 0.0))
    for K in 1:3
        r = xc_derivatives(f, Val(K), x...)
        @test r.vrho[2] === r.vsigma[3] === r.vtau[2] === 0.0
        K >= 2 && @test r.v2rho2[2] === r.v2rho2[3] === r.v2rhotau[3] === r.v2rhosigma[4] === 0.0
    end
    @test PerEntry.entries_ok(f, Val(2), x...)
end

# zk where a channel is cut: e/n with the caller's n. At (1.2e-15, 3e-16), σ = 0 and τ = (1e-25, 1e-26)
# below their floors, e is within 1e-6 of BigFloat; Libxc's zk = −9.046428707021505e-6 at (1.2e-15, 3e-16) is e/(1.2e-15 + 1e-15), (a).
@testitem "m062x_x zk at a cut channel" setup = [M06Reference, PerEntry] begin
    using .M06Reference: reldiff
    f = m062x_x()
    x = ((1.2e-15, 3.0e-16), (0.0, 0.0, 0.0), (1.0e-25, 1.0e-26))
    @test PerEntry.entries_ok(f, Val(1), x...)
    @test reldiff(xc_derivatives(f, Val(0), x...).e / (1.2e-15 + 1.0e-15), -9.046428707021505e-6) <= 1.0e-6
end

# The Float32 paragraph of section 7: n_thr = 1f-15, the σ floor floatmin(Float32), τ_thr = 1f-20;
# the cap never undoes the σ floor (8·n_thr·τ_thr = 8e-35 is above it); each rule holds in Float32.
@testitem "m062x_x Float32 thresholds" setup = [M06Reference] begin
    using .M06Reference: zeros_at
    f = m062x_x(Float32)
    @test f.thresholds.density === 1.0f-15
    @test f.thresholds.sigma_floor === floatmin(Float32)
    @test f.tau_threshold === 1.0f-20
    @test 8 * big(f.thresholds.density) * big(f.tau_threshold) > big(floatmin(Float32))
    for K in 0:3
        @test zeros_at(f, K, 2.0f-15, 0.0f0, 0.0f0)
        @test !zeros_at(f, K, 2.1f-15, 0.0f0, 0.0f0)
        @test xc_derivatives(f, Val(K), 1.0f-3, 0.0f0, 1.0f-10) == xc_derivatives(f, Val(K), 1.0f-3, floatmin(Float32), 1.0f-10)
        @test xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 0.0f0) == xc_derivatives(f, Val(K), 1.0f-3, 1.0f-30, 1.0f-20)
        τ = 1.0f-4 / (8 * 0.1f0) / 2
        @test xc_derivatives(f, Val(K), 0.1f0, 1.0f-4, τ) == xc_derivatives(f, Val(K), 0.1f0, (8 * 0.1f0) * τ, τ)
        p = ((1.0f-3, 1.0f-15), (1.0f-6, 0.0f0, 1.0f-30), (0.01f0, 1.0f-10))
        r = xc_derivatives(f, Val(K), p...)
        K >= 1 && @test r.vrho[2] === r.vsigma[3] === r.vtau[2] === 0.0f0
    end
end

# Restricted against polarized at (n/2, n/2, σ/4 ×3, τ/2 ×2): the restricted case is the α channel
# at (n/2, σ/4, τ/2) doubled, so the two agree within (b), 8 eps relative per entry (the halved and
# quartered inputs are exact; the remaining difference is the order of the sums); and they differ
# inside the threshold bands, where the restricted rules raise the totals but the polarized rules
# each channel's.
@testitem "m062x_x restricted against polarized" begin
    f = m062x_x()
    pol(n, σ, τ) = ((n / 2, n / 2), (σ / 4, σ / 4, σ / 4), (τ / 2, τ / 2))
    for (n, σ, τ) in ((0.01, 1.0e-3, 0.05), (1.0, 0.5, 2.0), (1.0, 0.5, 0.3), (100.0, 1.0e4, 2000.0), (1.0e-3, 1.0e-30, 2.5e-20), (3.0e-12, 5.0e-40, 1.0e-10), (0.1, 0.01, 0.05), (10.0, 3.0, 40.0))
        r = xc_derivatives(f, Val(1), n, σ, τ)
        p = xc_derivatives(f, Val(1), pol(n, σ, τ)...)
        @test abs(r.e - p.e) <= 8 * eps() * abs(r.e)
        @test abs(r.vrho - p.vrho[1]) <= 8 * eps() * abs(r.vrho)
        @test abs(r.vsigma - (p.vsigma[1] + p.vsigma[2] / 2 + p.vsigma[3]) / 4) <= 8 * eps() * abs(r.vsigma)
        @test abs(r.vtau - p.vtau[1]) <= 8 * eps() * abs(r.vtau)
    end
    for (n, σ, τ) in ((3.0e-14, 1.0e-30, 1.5e-20), (3.0e-15, 2.0e-40, 1.0e-10))
        @test xc_derivatives(f, Val(0), n, σ, τ).e != xc_derivatives(f, Val(0), pol(n, σ, τ)...).e
    end
end

# The uniform gas (σ = 0, τ = τ^LSDA, so w = 0): e = a₀·e^LSDA = 0.46·e^LSDA, (a) at n = 0.3
# against the spec's BigFloat zk = −0.22743116394255594, and 0.46·lda_x within (b): 8 eps relative per
# entry, the roundings of w near zero times f′(0) = a₁.
@testitem "m062x_x uniform-gas limit" setup = [M06Reference] begin
    using .M06Reference: tau_lsda, reldiff
    f, l = m062x_x(), lda_x()
    @test reldiff(xc_derivatives(f, Val(0), 0.3, 0.0, 0.38601485030759036).e / 0.3, -0.22743116394255594) <= 1.0e-6
    for n in (1.0e-6, 1.0e-2, 0.3, 1.0, 1.0e3)
        r, s = xc_derivatives(f, Val(1), n, 0.0, Float64(tau_lsda(n))), xc_derivatives(l, Val(1), n)
        @test abs(r.e - 0.46 * s.e) <= 8 * eps() * abs(0.46 * s.e)
    end
end

# Near full polarization: each channel is evaluated from its own inputs (A1), so the minority
# channel's entries are within 1e-6 of BigFloat at (n_α, n_β) = (0.01, 1e-12) and (1000, 1e-9).
@testitem "m062x_x near full polarization" setup = [M06Reference, PerEntry] begin
    using .M06Reference: channel_sigma, channel_tau
    f = m062x_x()
    for (na, nb) in ((0.01, 1.0e-12), (1000.0, 1.0e-9)), K in 0:2
        σa, σb = Float64(channel_sigma(na, 0.3)), Float64(channel_sigma(nb, 0.3))
        x = ((na, nb), (σa, 0.0, σb), (Float64(channel_tau(na, σa, 0.5)), Float64(channel_tau(nb, σb, 0.5))))
        @test PerEntry.entries_ok(f, Val(K), x...)
    end
end

# The parameter domain shared with `m06l_x` (tested there) holds for M06-2X's data: a functional
# without a VS98 term builds, exx outside [0, 1] and a non-finite a₂ throw their messages.
@testitem "m062x_x parameter domain" begin
    d = m062x_x()
    build(; a = d.a, exx = d.exx) = PureXC.M06Exchange{Float64}(a, nothing, d.αx, d.κ, d.μ, exx, d.thresholds, d.tau_threshold)
    @test build() isa PureXC.M06Exchange{Float64, Float64, Nothing}
    @test build(exx = 1.0) isa PureXC.M06Exchange
    @test_throws "xc: M06 exchange needs 0 ≤ exx ≤ 1" build(exx = 1.5)
    @test_throws "xc: M06 exchange needs 0 ≤ exx ≤ 1" build(exx = -0.1)
    @test_throws "xc: M06 exchange parameters must be finite" build(a = Base.setindex(d.a, Inf, 2))
end

# The exact-exchange fraction is data of the functional and of its composite: 0.54 through the
# functional and through an XC of it, and no output depends on it (the outputs for exx = 0.3 and
# exx = 0 equal those of m062x_x bit for bit).
@testitem "m062x_x exact-exchange fraction" begin
    f = m062x_x()
    @test exx_fraction(f) == 0.54 && exx_fraction(m062x_x(Float32)) === 0.54f0
    @test exx_fraction(XC(((1, f),))) == 0.54 && exx_fraction(XC(((1, f), (1, m06l_x())))) == 0.54
    pts = ((0.3, 0.02, 0.1), (1.0, 0.5, 3.0), ((0.3, 0.1), (0.02, 0.005, 0.01), (0.5, 0.2)))
    for e in (0.3, 0.0, 1.0)
        g = PureXC.M06Exchange{Float64}(f.a, f.d, f.αx, f.κ, f.μ, e, f.thresholds, f.tau_threshold)
        @test exx_fraction(g) == e
        for x in pts, K in 0:3
            @test xc_derivatives(g, Val(K), x...) == xc_derivatives(f, Val(K), x...)
        end
    end
end

# The forms that keep entries accurate at extremes: w = 2K/(K + t̃) − 1 in the series (its derivatives
# have no cancellation where t̃ ≫ K; those of (K − t̃)/(K + t̃) lose t̃/K relative, vtau 8e-6 off at
# τ = 1e12·τ^LSDA in Float64 and 825 eps against a bound of 81 at 1e4·τ^LSDA in Float32), and n^(−4/3)
# twice for x² in Float32 near n_thr (n^(−8/3) overflows), and F_x as (1 + κ) − κ²/(κ + μu) for μu ≥ κ
# (vsigma 31 % off in Float32 at s² = 2.3e7 with 1 + κμu/(κ + μu)).
@testitem "m062x_x accurate forms" setup = [M06Reference, PerEntry] begin
    using .M06Reference: tau_at
    using .PerEntry: entries_ok
    for K in 1:2
        @test entries_ok(m062x_x(), Val(K), 1.0, 0.0, Float64(tau_at(1.0, 0, 1.0e12)))
        @test entries_ok(m062x_x(Float32), Val(K), 1.0f0, 0.0f0, Float32(tau_at(1.0, 0, 1.0e4)))
    end
    @test entries_ok(m062x_x(Float32), Val(1), 2.5f-15, 1.0f-30, 1.0f-10)
end

# The domain: n_max of the meta-GGA family and s²_max of `_m06_x_s2_max` per channel above n_thr,
# of σ after rules 3–4 (a σ that the cap lowers is accepted); `_inputs_ok` agrees with
# `_check_inputs` at each point; α has no limit (τ up to floatmax), and the h term stays finite
# where z² would overflow.
@testitem "m062x_x domain limits" setup = [M06Reference] begin
    using .M06Reference: sigma_at, channel_sigma
    for T in (Float32, Float64), K in 0:4
        f = m062x_x(T)
        n = PureXC._mgga_density_max(f, T, Val(K))
        @test PureXC._inputs_ok(f, Val(K), n, zero(T), one(T))
        @test !PureXC._inputs_ok(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: m062x_x: total density" xc_derivatives(f, Val(K), nextfloat(n), zero(T), one(T))
        @test_throws "xc: m062x_x: total density" xc_derivatives(f, Val(K), (n, n), (zero(T), zero(T), zero(T)), (one(T), one(T)))
        @test PureXC._inputs_ok(f, Val(K), one(T), one(T), floatmax(T))
        m = big(PureXC._m06_x_s2_max(f, T, Val(K)))
        x = T(0.01)
        for (s2, inside) in ((m * (1 - big(2.0)^-10), true), (2 * m, false))
            σ = T(sigma_at(x, sqrt(s2)))
            isfinite(σ) || continue
            τ = 2 * σ / (8 * x)
            @test PureXC._inputs_ok(f, Val(K), x, σ, τ) == inside
            inside ? (@test isnothing(PureXC._check_inputs(f, Val(K), x, σ, τ))) :
                (@test_throws "xc: m062x_x: reduced gradient s²" xc_derivatives(f, Val(K), x, σ, τ))
            # The cap lowers σ to 8nτ: with τ = τ^W/4 the capped s² is a quarter of the input's.
            inside || @test PureXC._inputs_ok(f, Val(K), x, σ, τ / 8)
            ρp, σp = (x / 2, x / 2), (T(channel_sigma(x / 2, sqrt(s2))), zero(T), zero(T))
            isfinite(σp[1]) || continue
            τp = (2 * σp[1] / (8 * ρp[1]), one(T))
            @test PureXC._inputs_ok(f, Val(K), ρp, σp, τp) == inside
            inside || @test_throws "xc: m062x_x: reduced gradient s²_α" xc_derivatives(f, Val(K), ρp, σp, τp)
            ρq, σq, τq = reverse(ρp), (zero(T), zero(T), σp[1]), reverse(τp)
            @test PureXC._inputs_ok(f, Val(K), ρq, σq, τq) == inside
            inside || @test_throws "xc: m062x_x: reduced gradient s²_β" xc_derivatives(f, Val(K), ρq, σq, τq)
        end
        # A channel at or below n_thr is not limited.
        t = f.thresholds.density
        @test PureXC._inputs_ok(f, Val(K), 2t, floatmax(T), floatmax(T))
        @test PureXC._inputs_ok(f, Val(K), (t, one(T)), (floatmax(T), zero(T), one(T)), (floatmax(T), one(T)))
    end
    # x²·z near 1e39 (x² ≈ 3e12, z = 2t̃ − C_F ≈ 6e30, τ ≈ 1e30·τ^LSDA), beyond floatmax(Float32): every
    # output is finite.
    for K in 0:1
        @test all(v -> all(isfinite, v), xc_derivatives(m062x_x(Float32), Val(K), 4.8672178f-15, 1.7899294f-26, 4.0136228f6))
    end
end
