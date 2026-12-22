# Tests of `mpw91_x` from the spec `gga/gga_x_mpw91.md`. Restricted rows give (n, σ); polarized rows
# give ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ)), and vector fields are tuples in the layout of
# `xc_derivatives`.
@testmodule MPW91Reference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, (zk, vrho, vsigma), (v2rho2,
    # v2rhosigma, v2sigma2)) and polarized ((n_α, n_β), σ, (zk, vrho_α, vrho_β, vsigma_αα,
    # vsigma_αβ, vsigma_ββ)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, (-0.00995205793482731, -0.008886013500601567, -164377.39046880676), (-2348.597610903949, -2.3002758348621376e10, 9.081472961513647e18)),
        (0.01, 0.001, (-0.24609971713540324, -0.20366699612002107, -0.4667473502269373), (1.357534834988188, -30.549130146208427, 347.9329131617501)),
        (1.0, 0.5, (-0.7407966374485128, -0.9804771893991855, -0.0054387453991235814), (-0.33845202351742965, 0.00871972028827586, -0.0011010448170833123)),
        (100.0, 1.0e4, (-3.4286715765118445, -4.569819950687668, -6.533067480464965e-6), (-0.015265001873078728, 1.210076404493854e-7, -1.271252776619471e-10)),
    )
    const POLARIZED = (
        ((0.3, 0.1), (0.02, 0.005, 0.01), (-0.5780774317722024, -0.8284443773336699, -0.5659566261793934, -0.01983727688634504, 0.0, -0.07953748849484582)),
        ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (-0.9313016418285627, -1.2374995485044402, -0.1117007596723569, -0.003991484861341079, 0.0, -16.510830482825725)),
    )

    reldiff(got::Real, want::Real) = iszero(want) ? (iszero(got) ? 0.0 : Inf) : abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))
    total(ρ::Real) = ρ
    total(ρ::Tuple) = ρ[1] + ρ[2]

    # Section 5 in BigFloat: b, d, c = 100·X_s², β = 5(36π)^(−5/3), C_x and X_s.
    big_b() = big"0.00426"
    big_d() = big"3.72"
    big_xs() = 1 / (2 * cbrt(6 * big(π)^2))
    big_c() = 100 * big_xs()^2
    big_beta() = 5 / cbrt(36 * big(π))^5
    big_cx() = 3 / big(4) * cbrt(6 / big(π))

    # (E2) as written, with x = √p and sinh⁻¹ x = log(x + √(x² + 1)), and the parameters `b`, `c`,
    # `d`, `β`; independent of the package's code.
    function spec_F(p; b = big_b(), c = big_c(), d = big_d(), β = big_beta())
        Cx = big_cx()
        x = sqrt(p)
        num = b * p - (b - β) * p * exp(-c * p) - x^d / big(10)^6
        den = 1 + 6 * b * x * log(x + sqrt(x^2 + 1)) + x^d / (big(10)^6 * Cx)
        return 1 + num / (Cx * den)
    end
    # (E3): e = −2·C_x·(n/2)^(4/3)·F(p), p = (σ/4)/(n/2)^(8/3), σ already raised.
    spec_e(n, σ) = -2 * big_cx() * (n / 2)^(big(4) / 3) * spec_F((σ / 4) / (n / 2)^(big(8) / 3))

    # (e, vrho, vsigma, v2rho2, v2rhosigma, v2sigma2) of `spec_e` by nested ForwardDiff on BigFloat at
    # the current precision.
    function spec_outputs(n, σ)
        x = [big(n), big(σ)]
        e(v) = spec_e(v[1], v[2])
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        return (e(x), gr[1], gr[2], H[1, 1], H[1, 2], H[2, 2])
    end

    # The restricted σ at which the channel's x_σ² = p at the density n: σ = 4p·(n/2)^(8/3), and the
    # one at which the channel's PBE reduced gradient is s_σ (p = (s_σ/X_s)²).
    sigma_at_p(::Type{T}, n, p) where {T} = T(4 * big(p) * (big(n) / 2)^(big(8) / 3))
    sigma_at_s(::Type{T}, n, s) where {T} = sigma_at_p(T, n, (big(s) / big_xs())^2)
    # The σ of a channel n_σ at which its s_σ² = s2: σ_σσ = s2·c₆·n_σ^(8/3), c₆ = 4(6π²)^(2/3).
    channel_sigma(::Type{T}, nσ, s2) where {T} = T(big(s2) * 4 * cbrt(6 * big(π)^2)^2 * big(nσ)^(big(8) / 3))

    flat(field) = field isa Tuple ? field : (field,)
    allfinite(r) = all(x -> all(isfinite, flat(x)), values(r))
    zeros_at(f, K, x...) = all(x -> all(iszero, flat(x)), values(xc_derivatives(f, Val(K), x...)))

    # The points of the per-entry items: densities over the domain at the order K, each at σ of 0
    # and at the per-channel s² of `qs` (powers of two, each where σ is finite in T), restricted and
    # at the splits (n/2, n/2), (3n/4, n/4) and (n(1 − 10⁻⁶), 10⁻⁶·n). The s² span the small-x
    # range, the switch of `_mpw91_large_p` (2^6 at orders from 3: s² = 2^6/c₆ ≈ 2^0.07; 2^38:
    # s² ≈ 2^32.07), the overflow of p^(d/2) (2^63 in Float32, 2^545 in Float64), the underflow of
    # `_b88_h`'s first coefficient at p₀ = 2^649 and just below s²_max (2^(−2^−10) of it).
    function sweep(T, K, check)
        P = exponent(PureXC._gga_density_max(T, Val(K)))
        lim = exponent(PureXC._mpw91_x_s2_max(T, Val(K)))
        ns = T === Float64 ? T[2.5e-15, 1.0e-6, 1, 2.0^64, 2.0^P] : T[2.5e-15, 1.0e-6, 1, 2.0^P]
        qs = T === Float64 ? (-40, -4, 0, 4, 31, 33, 64, 545, 646, lim - 2.0^-10) : (-40, -4, 0, 4, 31, 33, 64, lim - 2.0^-10)
        f = mpw91_x(T)
        for n in ns, q in (nothing, qs...)
            σ = isnothing(q) ? zero(T) : sigma_at_p(T, n, big(2.0)^q * 4 * cbrt(6 * big(π)^2)^2)
            isfinite(σ) && check(f, Val(K), n, σ)
            for fr in ((big(1) / 2, big(1) / 2), (big(3) / 4, big(1) / 4), (1 - big(1.0e-6), big(1.0e-6)))
                ρ = (T(big(n) * fr[1]), T(big(n) * fr[2]))
                s = isnothing(q) ? (zero(T), zero(T)) : map(r -> channel_sigma(T, r, big(2.0)^q), ρ)
                all(isfinite, s) && check(f, Val(K), ρ, (s[1], zero(T), s[2]))
            end
        end
        return
    end
end

# Oracle: the spec's Libxc 7.0.0 reference rows, restricted orders 0 to 2 and polarized orders 0 and
# 1. Tolerance (a): 1e-6 relative, the user's floor; the spec measured the difference of (E1)–(E4) in
# BigFloat from these rows at ≤ 3.9e-16 at orders 0 and 1 (1.1e-14 at order 2), and at 1.2e-13 in the
# last polarized row, whose weak β channel (n_β/n = 1e-3) matches the bound eps·n/(2n_β) of the
# spec's section 7. Libxc's exact zeros (vsigma_αβ) are exact.
@testitem "reference values of mpw91_x" setup = [MPW91Reference] begin
    using .MPW91Reference: RESTRICTED, POLARIZED, reldiff, total
    f = mpw91_x()
    for (n, σ, w1, w2) in RESTRICTED
        r = xc_derivatives(f, Val(2), n, σ)
        @test reldiff((r.e / n, r.vrho, r.vsigma), w1) <= 1.0e-6
        @test reldiff((r.v2rho2, r.v2rhosigma, r.v2sigma2), w2) <= 1.0e-6
        r1 = xc_derivatives(f, Val(1), n, σ)
        @test reldiff((r1.e / n, r1.vrho, r1.vsigma), w1) <= 1.0e-6
    end
    for (ρ, σ, want) in POLARIZED
        r = xc_derivatives(f, Val(1), ρ, σ)
        @test reldiff((r.e / total(ρ), r.vrho..., r.vsigma...), want) <= 1.0e-6
        @test r.vsigma[2] == 0
        @test reldiff(xc_derivatives(f, Val(0), ρ, σ).e / total(ρ), want[1]) <= 1.0e-6
    end
end

# The code in BigFloat against (E2)–(E3) written independently from the spec (`spec_outputs`, nested
# ForwardDiff) at 512 bits, restricted, orders 0 to 2, at the section-9 rows. Bound (b): c·eps·N with
# c = 1 and N = 1e4 roundings of the 256-bit evaluations (each a few hundred operations), relative per
# entry.
@testitem "mpw91_x in BigFloat equals the spec formula" setup = [MPW91Reference] begin
    using .MPW91Reference: RESTRICTED, spec_outputs
    for (n, σ, _, _) in RESTRICTED
        r = setprecision(() -> xc_derivatives(mpw91_x(BigFloat), Val(2), big(n), big(σ)), BigFloat, 256)
        want = setprecision(() -> spec_outputs(n, σ), BigFloat, 512)
        got = (r.e, r.vrho, r.vsigma, r.v2rho2, r.v2rhosigma, r.v2sigma2)
        @test all(abs.(got .- want) .<= 1.0e4 .* ldexp.(abs.(want), -256))
    end
end

# Spec section 5. b and d are the decimals rounded once to the type; c and β are their BigFloat
# values rounded once (exact comparisons). C_x, 10⁻⁶/C_x and β/(C_x·X_s²) = 10/81 against the spec's
# printed digits, (a) to those digits (`PerEntry.agrees`).
@testitem "mPW91 constants" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: big_c, big_beta, big_cx, big_xs
    f = mpw91_x()
    @test (f.b, f.d) == (0.00426, 3.72)
    @test f.c == 1.6455307846020557 == Float64(big_c())
    @test f.β == 0.0018903811666999262 == Float64(big_beta())
    g = mpw91_x(Float32)
    @test (g.b, g.d, g.c, g.β) == (0.00426f0, 3.72f0, Float32(big_c()), Float32(big_beta()))
    h = mpw91_x(BigFloat)
    @test (h.b, h.d) == (big"0.00426", big"3.72")
    # Within one rounding of their own precision: |x − exact| ≤ 2^(−precision(x))·|x|.
    within(x, exact) = abs(x - exact) <= ldexp(abs(x), -precision(x))
    @test setprecision(() -> within(h.c, big_c()) && within(h.β, big_beta()), BigFloat, 1024)
    @test PerEntry.agrees(0.9305257363491, big(PureXC._lda_x_cx(Float64)), 14)
    @test PureXC._mpw91_cp(Float64) == 1.0746613026776463e-6 == Float64(1 / (big(10)^6 * big_cx()))
    @test PerEntry.agrees(0.12345679012345678, big(f.β) / (big(PureXC._lda_x_cx(Float64)) * big_xs()^2), 17)
    @test PerEntry.agrees(10 / 81, big_beta() / (big_cx() * big_xs()^2), 17)
    t = f.thresholds
    @test (t.density, t.sigma, t.zeta) == (1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
    @test t.sigma_floor == 1.0000000000000052e-40
    @test (kind(f), family(f)) == (:exchange, :gga)
    @test g isa PureXC.MPW91Exchange{Float32, Float32}
end

# (E3) against (E4): restricted (0.4, 0.08) and polarized (0.2, 0.2), (0.02, 0.02, 0.02) both give the
# spec's Libxc zk −0.547527204383528, (a) 1e-6. The restricted energy density as a series in (n, σ)
# equals the polarized one along n_α = n_β = n/2, σ_αα = σ_αβ = σ_ββ = σ/4 at orders 0 to 3 (σ/4 above
# the floor, which restricted input raises before the division), bound (b): c·eps·N per coefficient
# relative to the largest coefficient of its order, c = 1, N = 200 roundings (two evaluations of the
# same channel term, about 100 roundings on the path of a coefficient each).
@testitem "mPW91 spin scaling" setup = [MPW91Reference] begin
    using .MPW91Reference: reldiff
    using PureTaylor
    f = mpw91_x()
    @test reldiff(xc_derivatives(f, Val(0), 0.4, 0.08).e / 0.4, -0.547527204383528) <= 1.0e-6
    @test reldiff(xc_derivatives(f, Val(0), (0.2, 0.2), (0.02, 0.02, 0.02)).e / 0.4, -0.547527204383528) <= 1.0e-6
    for K in 0:3, (n, σ) in ((0.4, 0.08), (1.0e-6, 1.0e-14), (100.0, 1.0e4), (1.0, 1.0e-30))
        u = variable(Val(2), Val(K), Val(1), n, n)
        v = variable(Val(2), Val(K), Val(2), σ, max(σ, 1.0))
        er = PureXC._energy_density(f, u, v)
        ep = PureXC._energy_density(f, (u / 2, u / 2), (v / 4, v / 4, v / 4))
        for j in 0:K
            idx = (j * (j + 1) ÷ 2 + 1):((j + 1) * (j + 2) ÷ 2)
            m = maximum(i -> abs(er.c[i]), idx)
            @test all(i -> abs(er.c[i] - ep.c[i]) <= 200 * eps() * m, idx)
        end
    end
end

# Spec section 7, rules 1 and 2. Oracles: the spec's Libxc values, (a) 1e-6; exact zeros `==`.
@testitem "mPW91 thresholds rules 1 and 2" setup = [MPW91Reference] begin
    using .MPW91Reference: reldiff, zeros_at
    f = mpw91_x()
    for n in (0.999, 1.0, 1.001, 1.999, 2.0) .* 1.0e-15, K in 0:3
        @test zeros_at(f, K, n, 0.0)
    end
    r = xc_derivatives(f, Val(1), 2.001e-15, 0.0)
    @test reldiff(r.e / 2.001e-15, -9.31348019236007e-6) <= 1.0e-6
    @test reldiff(r.vsigma, -1.6477024549436957e17) <= 1.0e-6
    for ρ in ((0.6e-15, 0.3e-15), (0.9995e-15, 0.9995e-15)), K in 0:3
        @test zeros_at(f, K, ρ, (0.0, 0.0, 0.0))
    end
    @test reldiff(xc_derivatives(f, Val(0), (1.0005e-15, 1.0005e-15), (0.0, 0.0, 0.0)).e / 2.001e-15, -9.343936946268306e-6) <= 1.0e-6
    # A channel at or below n_thr contributes nothing: its entries are exact zeros, not Libxc's
    # rounding noise (7.8e-17 for vrho_β).
    σ = (1.0e-3, 0.0, 0.0)
    for ρβ in (0.0, 5.0e-16, 1.0e-15)
        r = xc_derivatives(f, Val(2), (0.01, ρβ), σ)
        @test reldiff(r.e / (0.01 + ρβ), -0.28469587014581527) <= 1.0e-6
        @test r.vrho[2] == 0 && r.vsigma[3] == 0 && r.v2rho2[3] == 0 && r.v2sigma2[6] == 0
    end
end

# Spec section 7, rule 3: σ below the floor gives the outputs at the floor. Restricted n = 3e-15:
# oracle `PerEntry.exact_entry` (the code in 512-bit BigFloat), which agrees with the spec's (E3)
# values to their printed digits; the Float64 outputs within (b) c·eps·N of it, c = 1, N = 1000. The
# floor at a weak channel (0.01, 3e-15): σ_ββ ∈ {0, σ_floor} give identical outputs (`==`) and
# vsigma_ββ equals (E4) in BigFloat, −5.256851396736723e16, (b) as above; Libxc's
# −5.255140071604288e16 differs by 3.3e-4, inside its weak-channel bound eps·n/(2n_β) = 0.37 of the
# spec's section 7, and is not a target.
@testitem "mPW91 thresholds rule 3" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: reldiff
    f = mpw91_x()
    fl = f.thresholds.sigma_floor
    ref = xc_derivatives(f, Val(2), 3.0e-15, fl)
    for σ in (0.0, 0.5e-40, 1.0e-40)
        @test xc_derivatives(f, Val(2), 3.0e-15, σ) == ref
    end
    @test xc_derivatives(f, Val(2), 3.0e-15, 1.5e-40) != ref
    x = (3.0e-15, fl)
    for (name, v) in ((:e, -1.0653990399051976e-5 * 3.0e-15), (:vsigma, -7.211157354931654e16), (:v2sigma2, -1.5240665875973651e56))
        w = PerEntry.exact_entry(f, Val(2), x, name)
        @test PerEntry.agrees(v, w, 16)
        @test abs(getfield(ref, name) - w) <= 1000 * eps() * abs(w)
    end
    a = xc_derivatives(f, Val(2), (0.01, 3.0e-15), (1.0e-3, 0.0, 0.0))
    @test a == xc_derivatives(f, Val(2), (0.01, 3.0e-15), (1.0e-3, 0.0, fl))
    w = PerEntry.exact_entry(f, Val(1), ((0.01, 3.0e-15), (1.0e-3, 0.0, 0.0)), :vsigma, 3)
    @test PerEntry.agrees(-5.256851396736723e16, w, 16)
    @test abs(a.vsigma[3] - w) <= 1000 * eps() * abs(w)
    @test 3.0e-4 < reldiff(-5.255140071604288e16, Float64(w)) < eps() * 0.01 / (2 * 3.0e-15)
end

# Spec section 4: e does not depend on σ_αβ. Bit-identical outputs for σ_αβ ∈ {−1e-3, 0, 3e-4}, and
# every entry with a σ_αβ derivative at orders 1 to 4 is an exact zero.
@testitem "mPW91 σ_αβ independence" begin
    f = mpw91_x()
    for K in 1:4, ρ in ((0.3, 0.1), (0.02, 1.0e-3))
        rs = [xc_derivatives(f, Val(K), ρ, (0.02, x, 0.01)) for x in (-1.0e-3, 0.0, 3.0e-4)]
        @test rs[1] == rs[2] == rs[3]
        r = rs[1]
        for (name, field) in pairs(r)
            m = match(r"sigma(\d*)$", String(name))
            isnothing(m) && continue
            b = isempty(m[1]) ? 1 : parse(Int, m[1])
            ms(k) = k == 0 ? [()] : [(i, t...) for i in 1:3 for t in ms(k - 1) if isempty(t) || t[1] >= i]
            sets = ms(b)
            for (j, v) in enumerate(field)
                2 in sets[mod1(j, length(sets))] && @test v == 0
            end
        end
    end
end

# Spec section 7, Limits: at n = 1 with σ at the floor (p_σ = 1.59e-40) the restricted vsigma is the
# x_σ → 0 limit −(β/2)(1/2)^(−4/3) = −0.002381731024250066, (a) 1e-6.
@testitem "mPW91 limit x_σ → 0" setup = [MPW91Reference] begin
    using .MPW91Reference: reldiff, big_beta
    r = xc_derivatives(mpw91_x(), Val(1), 1.0, 0.0)
    @test reldiff(r.vsigma, -0.002381731024250066) <= 1.0e-6
    @test reldiff(r.vsigma, Float64(-big_beta() / 2 * (big(1) / 2)^(-big(4) / 3))) <= 1.0e-6
end

# Spec section 7, the small-x singularity of the second σ derivative: restricted v2sigma2·n⁴ at n = 1
# and x_σ ∈ {1e-2, 1e-10, 1e-12, 1e-14, 1e-16} and at the floor, (a) to the spec's printed digits
# (`PerEntry.agrees`), and against `PerEntry.exact_entry` (the code in 512-bit BigFloat), (b) c·eps·N
# with c = 1 and N = 1000 roundings.
@testitem "mPW91 small-x singularity" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: sigma_at_p
    f = mpw91_x()
    for (x, v, d) in ((1.0e-2, -0.01539, 4), (1.0e-10, -0.01338, 4), (1.0e-12, -0.00807, 3), (1.0e-14, 0.0112, 3), (1.0e-16, 0.0812, 3), (nothing, 1.178, 4))
        σ = isnothing(x) ? 0.0 : sigma_at_p(Float64, 1.0, big(x)^2)
        got = xc_derivatives(f, Val(2), 1.0, σ).v2sigma2
        w = PerEntry.exact_entry(f, Val(2), (1.0, σ), :v2sigma2)
        @test PerEntry.agrees(v, w, d)
        @test PerEntry.agrees(v, big(got), d)
        @test abs(got - w) <= 1000 * eps() * abs(w)
    end
end

# Review Focus 4. At n = 3e-15 with σ at the floor the restricted zk, vsigma and v2sigma2 are the
# spec's (E3) values in BigFloat, and at n = 1 v2sigma2 is (E3)'s 1.17843… (not Libxc's 1.17836),
# (a) 1e-6. At s_σ = 1e3 to 1e6 (n = 1) F from (E2a) is within (b) c·eps·N of (E2) in 512-bit BigFloat
# (`spec_F`), c = 1, N = 64: the spec measured (E2a) in Float64 at 1.5e-15 to 3.3e-15.
@testitem "mPW91 at small and large x" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: reldiff, sigma_at_s, spec_F, big_cx, big_xs
    f = mpw91_x()
    r = xc_derivatives(f, Val(2), 3.0e-15, 0.0)
    @test reldiff(r.e / 3.0e-15, -1.0653990399051976e-5) <= 1.0e-6
    @test reldiff(r.vsigma, -7.211157354931654e16) <= 1.0e-6
    @test reldiff(r.v2sigma2, -1.5240665875973651e56) <= 1.0e-6
    v = xc_derivatives(f, Val(2), 1.0, 0.0).v2sigma2
    @test reldiff(v, 1.17843) <= 1.0e-5 && reldiff(v, 1.17836) > 1.0e-5
    # F = e/(−2·C_x·(1/2)^(4/3)) at n = 1; the large-x values of section 7 to their printed digits.
    for (s, F, digits) in ((10, 1.7068, 5), (30, 0.3916, 4), (100, 4.75e-2, 3), (1.0e3, 8.68e-4, 3), (1.0e4, 1.64e-5, 3), (1.0e6, 5.96e-9, 3))
        σ = sigma_at_s(Float64, 1.0, s)
        got = xc_derivatives(f, Val(0), 1.0, σ).e / Float64(-2 * big_cx() * (big(1) / 2)^(big(4) / 3))
        @test PerEntry.agrees(F, big(got), digits)
        if s >= 1.0e3
            want = setprecision(() -> spec_F((big(σ) / 4) / (big(1) / 2)^(big(8) / 3)), BigFloat, 512)
            @test abs(got - want) <= 64 * eps() * abs(want)
        end
    end
end

# Review Focus 5 (spec section 7, Float32 at the σ floor): with Float32 inputs at σ = 0 (raised to
# floatmin(Float32)), restricted v2sigma2 is 0.597 (n = 1), 1.43e-4 (10), 3.40e-8 (100), 2.23e-10
# (400) and 8.06e-12 (1e3), (a) to the printed digits; every output at orders 0 to 3 is finite there
# and per entry within `PerEntry.float32_bound`.
@testitem "mPW91 Float32 at the σ floor" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: allfinite
    g = mpw91_x(Float32)
    @test PureXC._float32_max_order(typeof(g)) == 1
    for (n, v) in ((1.0f0, 0.597), (10.0f0, 1.43e-4), (100.0f0, 3.4e-8), (400.0f0, 2.23e-10), (1.0f3, 8.06e-12))
        @test PerEntry.agrees(v, big(xc_derivatives(g, Val(2), n, 0.0f0).v2sigma2), 3)
        for K in 0:3
            @test allfinite(xc_derivatives(g, Val(K), n, 0.0f0))
            @test PerEntry.entries_ok(g, Val(K), n, 0.0f0)
        end
    end
end

# The amended rule for large p (spec section 7): above the overflow of p^(d/2) (s² > 2^62.89 in
# Float32, 2^544.61 in Float64) and above p₀ = 2^649, where the first coefficient of `_b88_h` is
# below the coefficient floor (`_b88_large_y`), up to s²_max, every output is finite (no Inf/Inf) and
# within its per-entry bound of `PerEntry.entries_ok` (Float64: 1e-6; Float32: `float32_bound`, (b)),
# restricted and polarized, orders 0 to 3.
@testitem "mPW91 at large p" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: channel_sigma, allfinite
    for T in (Float32, Float64), K in 0:3
        f = mpw91_x(T)
        lim = exponent(PureXC._mpw91_x_s2_max(T, Val(K)))
        qs = T === Float32 ? (63, 64, 100, lim - 2.0^-10) : (545, 560, 644, 700, 1000, lim - 2.0^-10)
        for q in qs, n in (T(1.0e-10), one(T), T(2.0^32))
            σ = channel_sigma(T, n / 2, big(2.0)^q) * 4
            isfinite(σ) || continue
            @test allfinite(xc_derivatives(f, Val(K), n, σ))
            @test PerEntry.entries_ok(f, Val(K), n, σ)
            ρ = (n * 3 / 4, n / 4)
            s = map(r -> channel_sigma(T, r, big(2.0)^q), ρ)
            all(isfinite, s) || continue
            @test PerEntry.entries_ok(f, Val(K), ρ, (s[1], zero(T), s[2]))
        end
    end
end

# The misprinted values of section 5 (b = 0.0046, d = 3.73) and the rounded c = 1.6455 change at least
# one output of the section-9 rows by more than 1e-6 (the spec measured 3.9e-2, 2.3e-2 and 2.2e-5).
@testitem "mPW91 parameter discrimination" setup = [MPW91Reference] begin
    using .MPW91Reference: RESTRICTED, reldiff
    d = mpw91_x()
    for (b, c, dd) in ((0.0046, d.c, d.d), (d.b, d.c, 3.73), (d.b, 1.6455, d.d))
        f = PureXC.MPW91Exchange{Float64}(b, c, dd, d.β, d.thresholds)
        worst = maximum(RESTRICTED) do (n, σ, w1, w2)
            r = xc_derivatives(f, Val(2), n, σ)
            reldiff((r.e / n, r.vrho, r.vsigma, r.v2rho2, r.v2rhosigma, r.v2sigma2), (w1..., w2...))
        end
        @test worst > 1.0e-6
    end
end

# The parameter gradient: b, c or β a Taylor variable gives ∂e/∂p; oracle the same functional in
# BigFloat with the same Taylor{BigFloat} parameter (the exact derivative of the function the code
# evaluates). Bound (b): c·eps·N relative to |∂e/∂p| + |e|, c = 1, N = 1000, at points of the small
# form and of the large form (s² = 2^40).
@testitem "mpw91_x parameter gradients" setup = [MPW91Reference] begin
    using .MPW91Reference: channel_sigma
    using PureTaylor
    names = (:b, :c, :β)
    function build(i, v)
        d = mpw91_x(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        ps = Base.setindex((d.b, d.c, d.β), v, i)
        return PureXC.MPW91Exchange{typeof(v)}(ps[1], ps[2], d.d, ps[3], d.thresholds)
    end
    big_s = Float64(channel_sigma(BigFloat, 0.5, big(2.0)^40) * 4)
    for i in eachindex(names)
        p64 = getfield(mpw91_x(), names[i])
        f = build(i, variable(Val(1), Val(1), Val(1), p64))
        fb = build(i, variable(Val(1), Val(1), Val(1), big(p64)))
        for x in ((0.01, 1.0e-3), (1.0, 0.5), (1.0, big_s), ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)))
            e = energy_density(f, x...)
            eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
            @test e isa Taylor
            d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
            @test abs(d - db) <= 1000 * eps() * (abs(db) + abs(PureTaylor.value(eb)))
            @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= 1000 * eps() * abs(PureTaylor.value(eb))
        end
    end
    # Without a gradient σ is raised to its floor, where d/2·log p is below the domain of `fast_exp` (except in Float64 at n = 1); against BigFloat with the same
    # floor. Bound (b): 1000 eps, that of the points above.
    for (T, ns) in ((Float32, (1.0f0, 1.0f-3, 1.0f-6)), (Float64, (1.0, 2.0e47))), n in ns
        d = mpw91_x(T)
        v, vb = variable(Val(1), Val(1), Val(1), d.b), variable(Val(1), Val(1), Val(1), big(d.b))
        e = energy_density(PureXC.MPW91Exchange{typeof(v)}(v, d.c, d.d, d.β, d.thresholds), n, zero(T))
        fb = PureXC.MPW91Exchange{typeof(vb)}(vb, big(d.c), big(d.d), big(d.β), PureXC._thresholds_in(BigFloat, d.thresholds))
        eb = energy_density(fb, big(n), big(0.0))
        value, slope = PureTaylor.value(eb), PureTaylor.coefficient(eb, (1,))
        @test abs(PureTaylor.value(e) - value) <= 1000 * eps(T) * abs(value)
        @test abs(PureTaylor.coefficient(e, (1,)) - slope) <= 1000 * eps(T) * (abs(slope) + abs(value))
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(build(1, variable(Val(1), Val(1), Val(1), 0.00426)), Val(1), 0.3, 0.1)
end

# Per entry (`PerEntry.entries_ok`: 1e-6 relative in Float64, the user's floor; `float32_bound` in
# Float32, (b)) over the points of `sweep`, orders 0 to 3.
@testitem "mpw91_x per entry at orders 0 to 3" setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: sweep
    for T in (Float64, Float32), K in 0:3
        sweep(T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The same at order 4. Runs only with PUREXC_SWEEP=1.
@testitem "mpw91_x per entry at order 4" tags = [:sweep] setup = [MPW91Reference, PerEntry] begin
    using .MPW91Reference: sweep
    for T in (Float64, Float32), K in 4:4
        sweep(T, K, (x...) -> (@test PerEntry.entries_ok(x...)))
    end
end

# The domain: n_max of the GGA family and s²_max of `_mpw91_x_s2_max` per channel above n_thr;
# `_inputs_ok` agrees with `_check_inputs` at each point.
@testitem "mpw91_x domain limits" setup = [MPW91Reference] begin
    using .MPW91Reference: channel_sigma
    for T in (Float32, Float64), K in 0:3
        f = mpw91_x(T)
        @test PureXC._gga_density_max(f, T, Val(K)) == PureXC._gga_density_max(T, Val(K))
        n = PureXC._gga_density_max(T, Val(K))
        for (ρ, σ) in ((n, zero(T)), ((n / 2, n / 2), (zero(T), zero(T), zero(T))))
            @test PureXC._inputs_ok(f, Val(K), ρ, σ)
            @test isnothing(PureXC._check_inputs(f, Val(K), ρ, σ))
        end
        for (ρ, σ) in ((nextfloat(n), zero(T)), ((n, n), (zero(T), zero(T), zero(T))))
            @test !PureXC._inputs_ok(f, Val(K), ρ, σ)
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ, σ)
        end
        m = big(PureXC._mpw91_x_s2_max(T, Val(K)))
        x = T(2.0^-20)
        inside = channel_sigma(T, x / 2, m * (1 - big(2.0)^-10)) * 4
        if isfinite(inside)
            @test PureXC._inputs_ok(f, Val(K), x, inside)
            @test isnothing(PureXC._check_inputs(f, Val(K), x, inside))
        end
        above = channel_sigma(T, x / 2, 2 * m) * 4
        if isfinite(above)
            @test !PureXC._inputs_ok(f, Val(K), x, above)
            @test_throws "xc: reduced gradient" xc_derivatives(f, Val(K), x, above)
        end
        # A channel at or below n_thr is not limited.
        t, gm = f.thresholds.density, floatmax(T)
        for (ρ, σ) in ((2t, gm), ((t, one(T)), (gm, zero(T), one(T))))
            @test PureXC._inputs_ok(f, Val(K), ρ, σ)
            @test isnothing(PureXC._check_inputs(f, Val(K), ρ, σ))
        end
    end
end

@testitem "mpw91_x result types" begin
    r = @inferred xc_derivatives(mpw91_x(Float32), Val(3), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
    @test r.e isa Float32 && all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end])
    @test (@inferred xc_derivatives(mpw91_x(Float32), Val(1), 0.3f0, 0.02f0)).vsigma isa Float32
    @test (@inferred xc_derivatives(mpw91_x(Float32), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float32
    @test (@inferred xc_derivatives(mpw91_x(), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float64
    @test (@inferred energy_density(mpw91_x(Float32), 0.3f0, 0.02f0)) isa Float32
    @test (@inferred xc_derivatives(mpw91_x(BigFloat), Val(2), 0.3, 0.02)).v2sigma2 isa BigFloat
end

@testitem "mpw91_x allocates nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64)
        f = mpw91_x(T)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))
        for K in (1, 2)
            xc_derivatives(f, Val(K), ρ, σ)
            xc_derivatives(f, Val(K), ρp, σp)
            @test (@test_noalloc xc_derivatives(f, Val(K), ρ, σ)) isa NamedTuple
            @test (@test_noalloc xc_derivatives(f, Val(K), ρp, σp)) isa NamedTuple
        end
        for (ρa, σa) in ((fill(T(0.3), 4), fill(T(0.02), 4)), (repeat([T(0.3), T(0.1)], 1, 4), repeat([T(0.02), T(0.005), T(0.01)], 1, 4)))
            out = xc_outputs(f, Val(2), ρa, σa)
            xc_evaluate!(out, f, Val(2), ρa, σa)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), ρa, σa)) isa NamedTuple
        end
    end
    f0 = mpw91_x()
    b = variable(Val(1), Val(1), Val(1), f0.b)
    f = PureXC.MPW91Exchange{typeof(b)}(b, f0.c, f0.d, f0.β, f0.thresholds)
    energy_density(f, 0.3, 0.02)
    @test (@test_noalloc energy_density(f, 0.3, 0.02)) isa Taylor
end

# The array call equals the point calls (==) at points that take another form or seed than the
# default path: the large form (s² = 2^40 and 2^100; Float32 orders 0 and 1 there evaluate in
# Float64), and from order 2 the scaled form of p^(d/2) with a lowered σ seed (σ at the floor at a
# large density), next to ordinary points; restricted and polarized.
@testitem "mpw91_x array call at points of other forms" setup = [MPW91Reference] begin
    using .MPW91Reference: channel_sigma
    for T in (Float64, Float32), K in 0:3
        f = mpw91_x(T)
        nb = T === Float64 ? T(2.0^256) : T(2.0^40)
        ρ = T[0.3, 1.0, 1.0e-6, nb, 0.01]
        σ = T[0.02, channel_sigma(T, 0.5, big(2.0)^40) * 4, channel_sigma(T, 0.5e-6, big(2.0)^100) * 4, 0, 1.0e-3]
        out = xc_outputs(f, Val(K), ρ, σ)
        xc_evaluate!(out, f, Val(K), ρ, σ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j])
            for name in keys(r)
                @test out[name][1, j] === getfield(r, name)
            end
        end
        ρp = T[0.3 1.0 nb; 0.1 1.0e-6 1.0]
        σp = T[0.02 channel_sigma(T, 1.0, big(2.0)^40) 0; 0.005 0 0; 0.01 0 channel_sigma(T, 1.0, big(2.0)^40)]
        outp = xc_outputs(f, Val(K), ρp, σp)
        xc_evaluate!(outp, f, Val(K), ρp, σp)
        for j in axes(ρp, 2)
            r = xc_derivatives(f, Val(K), (ρp[1, j], ρp[2, j]), (σp[1, j], σp[2, j], σp[3, j]))
            for name in keys(r)
                @test Tuple(outp[name][:, j]) === MPW91Reference.flat(getfield(r, name))
            end
        end
    end
end

@testitem "mpw91_x widens to its default" begin
    f = mpw91_x(Float32)
    w = PureXC._widened(f, Float64)
    @test (w.b, w.c, w.d, w.β) === (mpw91_x().b, mpw91_x().c, mpw91_x().d, mpw91_x().β)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    g = PureXC.MPW91Exchange{Float32}(0.0043f0, f.c, f.d, f.β, f.thresholds)
    @test PureXC._widened(g, Float64).b == Float64(0.0043f0)
end
