# Tests of `p86_c` from the spec `gga/gga_c_p86.md`. Restricted rows give (n, σ); polarized rows give
# ((n_α, n_β), (σ_αα, σ_αβ, σ_ββ)), and vector fields are tuples in the layout of `xc_derivatives`.
@testmodule P86Reference begin
    using PureXC
    using ForwardDiff

    # Spec section 9, Libxc 7.0.0, Float64: restricted (n, σ, (zk, vrho, vsigma, v2rho2,
    # v2rhosigma, v2sigma2)) and polarized ((n_α, n_β), σ, (zk, vrho_α, vrho_β, vsigma_αα,
    # vsigma_αβ, vsigma_ββ)).
    const RESTRICTED = (
        (1.0e-6, 1.0e-14, (-0.0036560018652722487, -0.006876876227512578, 83642.94975916007, -902.2547604096553, -3.238278333545902e10, -3.2270386544338514e18)),
        (0.001, 0.01, (-0.025005757988169952, -0.029955725522331594, -1.3227852365840871e-31, -5.579795873131584, -1.2744956827240438e-26, 5.106415950134035e-28)),
        (0.01, 0.001, (0.0046027631709447195, -0.024995458072530764, 0.12008533526580045, -10.888573771545207, 42.4792113048975, -239.09567503551966)),
        (0.1, 0.05, (-0.03012982375229671, -0.07331164400538906, 0.03155780306755878, -0.08790998244519041, 0.004859291848729779, -0.3545297203022999)),
        (1.0, 0.5, (-0.0687869639222926, -0.08098310113018435, 0.003450712278794273, -0.004440907686687756, -0.0037349589614856663, -0.0007188584365880001)),
        (100.0, 1.0e4, (-0.1118340214776186, -0.12347656793089794, 8.066617616524774e-6, -7.715761326509538e-5, -9.497937988353777e-8, -5.4180054817979074e-11)),
    )
    const POLARIZED = (
        ((0.3, 0.1), (0.02, 0.005, 0.01), (-0.055705858829505094, -0.05189931581916574, -0.10476334282998667, 0.011274460621648124, 0.022548921243296247, 0.011274460621648124)),
        ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6), (-0.036244206953500266, -0.04352454992887064, -0.23497031430189935, 0.0027380218980739856, 0.005476043796147971, 0.0027380218980739856)),
        ((0.02, 0.01), (1.0e-3, -2.0e-4, 5.0e-4), (-0.032850289110934655, -0.05101350057879255, -0.07188705272137648, 0.22361167705790555, 0.4472233541158111, 0.22361167705790555)),
    )

    # The decimals of spec section 5: a, b, α, β, γ, δ and f̃_P.
    const DECIMALS = ("0.001667", "0.002568", "0.023266", "7.389e-6", "8.723", "0.472", "0.19195")

    reldiff(got::Real, want::Real) = abs(got - want) / abs(want)
    reldiff(got::Tuple, want::Tuple) = maximum(map(reldiff, got, want))

    # The restricted (zk, vrho, vsigma, v2rho2, v2rhosigma, v2sigma2) of an order-2 result at n.
    outputs6(r, n) = (r.e / n, r.vrho, r.vsigma, r.v2rho2, r.v2rhosigma, r.v2sigma2)

    # (E1)–(E6) written here from the spec in BigFloat with the decimals parsed, restricted, with
    # the PZ81 local part of `lda/lda_c_pz.md` (E1)/(E2) on the exact r_s; independent of the
    # package's code. σ is the raised σ.
    const PZ_U = ("-0.1423", "1.0529", "0.3334", "0.0311", "-0.048", "0.0020", "-0.0116")
    function spec_e(n, σ)
        a, b, α, β, γ, δ, fP = map(s -> parse(BigFloat, s), DECIMALS)
        g, β1, β2, A, B, Cc, D = map(s -> parse(BigFloat, s), PZ_U)
        rs = cbrt(3 / (4 * big(π) * n))
        ε = rs >= 1 ? g / (1 + β1 * sqrt(rs) + β2 * rs) : A * log(rs) + B + Cc * rs * log(rs) + D * rs
        C = a + (b + α * rs + β * rs^2) / (1 + γ * rs + δ * rs^2 + 10000 * β * rs^3)
        Φ = fP * (a + b) / C * sqrt(σ) / n^(big(7) / 6)
        return n * ε + exp(-Φ) * C * σ / n^(big(4) / 3)
    end
    # (e, vrho, vsigma, v2rho2, v2rhosigma, v2sigma2) of `spec_e` by nested ForwardDiff on BigFloat.
    function spec_outputs(n, σ)
        x = [big(n), big(σ)]
        e(v) = spec_e(v[1], v[2])
        gr = ForwardDiff.gradient(e, x)
        H = ForwardDiff.hessian(e, x)
        return (e(x), gr[1], gr[2], H[1, 1], H[1, 2], H[2, 2])
    end

    # The σ at which Φ of (E3) takes the value φ at the restricted density n, in BigFloat.
    function sigma_at_phi(n, φ)
        a, b, α, β, γ, δ, fP = map(s -> parse(BigFloat, s), DECIMALS)
        rs = cbrt(3 / (4 * big(π) * big(n)))
        C = a + (b + α * rs + β * rs^2) / (1 + γ * rs + δ * rs^2 + 10000 * β * rs^3)
        return (φ * C * big(n)^(big(7) / 6) / (fP * (a + b)))^2
    end

    # (σ_αα, σ_αβ, σ_ββ) = σ·(a², a·b, b²) in T, parallel gradients, with σ_αβ rounded down from
    # √σ_αα·√σ_ββ of the rounded components so that it stays inside its bound.
    function split_sigma(::Type{T}, σ, a, b) where {T}
        saa, sbb = T(big(σ) * a^2), T(big(σ) * b^2)
        return (saa, T(sqrt(big(saa)) * sqrt(big(sbb)), RoundDown), sbb)
    end

    # The roundings N of eps/2 that reach one output entry of a polarized order-2 evaluation, for
    # bound (b) c·eps·N with c = 1, counted as in "lda_c_pz agrees with BigFloat" (a series operation
    # on series of L = 10 coefficients rounds at most 2L = 20 times; a univariate function costs
    # K = 3 Horner steps of a series product plus 4 roundings of its scalar kernel): the PZ81 part,
    # 1200; the gradient term, 35 series operations (D: 8, q: 6, C and C(∞)/C: 2, the powers of m:
    # 3, K: 2, Φ: 4, T: 2, d²: 2, the products n·ε and the sums: 4, the conversion: 2), 700, and 9
    # univariate functions (two inverses, the square roots of σ_tot and of d², the cube root of n,
    # the square root of r_s, exp and two powers 5/3), 9·3·20 = 540, and their kernels, 36.
    # N = 1200 + 700 + 540 + 36 = 2476; the bound takes 2500.
    const N_B = 2500

    # The σ input of a sweep point ρ of `sweep_points` (PBEReference) in T at which Φ of the total
    # density is φ (σ = 0 for φ = 0): restricted σ_tot, polarized (σ_αα, σ_αβ, σ_ββ) of `split_sigma`
    # with the channels' fractions; `nothing` where σ_tot is not finite in T.
    function p86_sweep_sigma(::Type{T}, ρ, φ) where {T}
        n = ρ isa Tuple ? big(ρ[1]) + big(ρ[2]) : big(ρ)
        σ = iszero(φ) ? big(0) : sigma_at_phi(n, φ)
        isfinite(T(σ)) || return nothing
        ρ isa Tuple || return T(σ)
        return split_sigma(T, σ, big(ρ[1]) / n, big(ρ[2]) / n)
    end

    # `check(f, Val(K), ρ, σ)` at every point of `points(pbe_c, T, K)` (`sweep_points` of PBEReference),
    # Float32 and Float64, at the orders `Ks`.
    function p86_sweep(Ks, check, points)
        for T in (Float32, Float64), K in Ks
            f = p86_c(T)
            for ρ in points(pbe_c, T, K), φ in (0, 1, 60)
                σ = p86_sweep_sigma(T, ρ, φ)
                isnothing(σ) || check(f, Val(K), ρ, σ)
            end
        end
        return
    end

    flat(field) = field isa Tuple ? field : (field,)
    allfinite(r) = all(x -> all(isfinite, flat(x)), values(r))
    zeros_at(f, K, x...) = all(x -> all(iszero, flat(x)), values(xc_derivatives(f, Val(K), x...)))
end

# Oracle: the spec's Libxc 7.0.0 reference rows, restricted orders 0 to 2 and polarized orders 0 and
# 1. Tolerance (a): 1e-6 relative, the user's floor; the spec measured the difference of (E1)–(E6)
# in BigFloat from these rows at 4.6e-16 to 5.5e-14.
@testitem "reference values of p86_c" setup = [P86Reference] begin
    using .P86Reference: RESTRICTED, POLARIZED, reldiff, outputs6
    f = p86_c()
    for (n, σ, want) in RESTRICTED
        r = xc_derivatives(f, Val(2), n, σ)
        @test reldiff(outputs6(r, n), want) <= 1.0e-6
        # Exact: the value is formed by the same operations at every order.
        @test energy_density(f, n, σ) == r.e
    end
    for (ρ, σ, want) in POLARIZED
        r = xc_derivatives(f, Val(1), ρ, σ)
        @test reldiff((r.e / (ρ[1] + ρ[2]), r.vrho..., r.vsigma...), want) <= 1.0e-6
        @test energy_density(f, ρ, σ) == r.e
    end
end

# The code in BigFloat against (E1)–(E6) written independently from the spec (`spec_outputs`, nested
# ForwardDiff), restricted, orders 0 to 2, at the section-9 rows. Bound (b): c·eps·N with c = 1 and
# N = 1e4 roundings of the 256-bit evaluations (each a few hundred operations), relative per entry.
@testitem "p86_c in BigFloat equals the spec formula" setup = [P86Reference] begin
    using .P86Reference: RESTRICTED, spec_outputs, outputs6
    f = p86_c(BigFloat)
    for (n, σ, _) in RESTRICTED
        r = xc_derivatives(f, Val(2), big(n), big(σ))
        want = spec_outputs(n, σ)
        got = (r.e, r.vrho, r.vsigma, r.v2rho2, r.v2rhosigma, r.v2sigma2)
        @test all(abs.(got .- want) .<= 1.0e4 * eps(BigFloat) .* abs.(want))
    end
end

# Spec section 5. Exact: each decimal rounded once to the type; the products as stated.
@testitem "P86 constants" setup = [P86Reference] begin
    using .P86Reference: DECIMALS
    names = (:a, :b, :α, :β, :γ, :δ, :ftilde)
    for (i, name) in enumerate(names)
        @test getfield(p86_c(), name) == parse(Float64, DECIMALS[i])
        @test getfield(p86_c(Float32), name) == Float32(parse(Float64, DECIMALS[i]))
        @test getfield(p86_c(BigFloat), name) == parse(BigFloat, DECIMALS[i])
    end
    @test 1.745 * 0.11 == 0.19195
    @test 1.0e4 * 7.389e-6 == 0.07389
    f = p86_c()
    # Bound (b): one rounding of a + b, c = 1, N = 1.
    @test abs(f.a + f.b - 0.004235) <= eps(0.004235)
    t = f.thresholds
    @test (t.density, t.sigma, t.zeta) == (1.0e-15, 1.0000000000000027e-20, 2.220446049250313e-16)
    @test t.sigma_floor == 1.0000000000000052e-40
    t32 = p86_c(Float32).thresholds
    @test (t32.density, t32.sigma, t32.zeta, t32.sigma_floor) == (1.0f-15, 1.0f-20, eps(Float32), floatmin(Float32))
    @test f.pz.U == lda_c_pz().U && f.pz.P == lda_c_pz().P
    @test kind(f) == :correlation
    @test family(f) == :gga
end

# Spec section 7, rule 1. Oracle: the spec's Libxc values, tolerance (a) 1e-6 relative.
@testitem "P86 thresholds rule 1" setup = [P86Reference] begin
    using .P86Reference: reldiff, zeros_at
    f = p86_c()
    for K in 0:3
        @test zeros_at(f, K, 0.999e-15, 1.0e-35)
        @test zeros_at(f, K, (0.5e-15, 0.4999e-15), (1.0e-35, 0.0, 1.0e-35))
        @test !zeros_at(f, K, (0.5e-15, 0.5e-15), (1.0e-35, 0.0, 1.0e-35))
    end
    @test reldiff(xc_derivatives(f, Val(0), 1.0e-15, 1.0e-35).e / 1.0e-15, 0.0010168613945294237) <= 1.0e-6
    @test reldiff(xc_derivatives(f, Val(0), 1.0e-15, 0.0).e / 1.0e-15, -6.7771033103075105e-6) <= 1.0e-6
end

# Spec section 7, rule 2. Oracles as each line states.
@testitem "P86 thresholds rule 2" setup = [P86Reference, PerEntry] begin
    using .P86Reference: reldiff, N_B
    f = p86_c()
    fl = f.thresholds.sigma_floor
    σ = (1.0e-4, 0.0, 0.0)
    ref = xc_derivatives(f, Val(2), (0.01, 0.0), σ)
    # v2rho2_ββ: oracle `exact_spec` in BigFloat, not Libxc (1.7549140337750182e9, from the
    # rounded ζ); the exact value agrees with the spec's BigFloat value to its 16 printed digits, and
    # the Float64 entry is within bound (b) of it, c·eps·N with c = 1, N = N_B.
    exact_ββ = PerEntry.exact_entry(f, Val(2), ((0.01, 0.0), σ), :v2rho2, 3)
    @test PerEntry.agrees(1.753978797021134e9, exact_ββ, 16)
    for ρβ in (0.0, 0.5e-15, 1.0e-15)
        r = xc_derivatives(f, Val(2), (0.01, ρβ), σ)
        # Exact: the same raised densities with the same seeds; e uses the caller's n.
        for name in keys(ref)[2:end]
            @test getfield(r, name) == getfield(ref, name)
        end
        @test reldiff(r.e / (0.01 + ρβ), -0.011417642110552002) <= 1.0e-6
        @test reldiff(r.vrho[2], -0.13614111814172844) <= 1.0e-6
        @test abs(r.v2rho2[3] - exact_ββ) <= N_B * eps() * abs(exact_ββ)
    end
    @test xc_derivatives(f, Val(2), (0.01, 1.5e-15), σ).vrho != ref.vrho
    for ρ in ((0.5e-15, 0.5e-15), (0.6e-15, 0.6e-15))
        r = xc_derivatives(f, Val(0), ρ, (0.0, 0.0, 0.0))
        @test reldiff(r.e / (ρ[1] + ρ[2]), -8.539766833851508e-6) <= 1.0e-6
    end
    # The σ outputs at a raised channel. Oracle: `exact_spec` in BigFloat, which agrees with the spec's
    # BigFloat values to their 16 printed digits; bound (b) c·eps·N, c = 1, N = N_B.
    s = (1.0e-2, 0.0, fl)
    want = ((:vsigma, 1, -0.019247733024050247), (:v2rhosigma, 1, -3.9440896089017947), (:v2rhosigma, 4, -5.548067357450317), (:v2sigma2, 1, 2.6503615892327255))
    for (name, i, v) in want
        x = PerEntry.exact_entry(f, Val(2), ((0.01, 0.0), s), name, i)
        @test PerEntry.agrees(v, x, 16)
        for ρβ in (0.0, 0.5e-15, 1.0e-15)
            @test abs(getfield(xc_derivatives(f, Val(2), (0.01, ρβ), s), name)[i] - x) <= N_B * eps() * abs(x)
        end
    end
end

# Spec section 4: e depends on the σ components only through σ_tot. Exact by the output map: each
# σ_αβ index of a partial derivative is the σ_tot derivative times 2 (S4).
@testitem "P86 σ symmetry" begin
    using PureTaylor: multi_indices
    f = p86_c()
    for K in 1:4, (ρ, σ) in (((0.3, 0.3), (0.02, 0.01, 0.02)), ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)))
        r = xc_derivatives(f, Val(K), ρ, σ)
        @test r.vsigma[1] == r.vsigma[3] == r.vsigma[2] / 2
        # Every field with a σ derivative: the entries of the same ρ multiset and σ count in σ_αβ
        # agree after division by 2^count.
        for (name, field) in pairs(r)
            s = String(name)
            occursin("sigma", s) || continue
            m = match(r"sigma(\d*)$", s)
            b = isempty(m[1]) ? 1 : parse(Int, m[1])
            ms(m) = m == 0 ? [()] : [(i, r...) for i in 1:3 for r in ms(m - 1) if isempty(r) || r[1] >= i]
            σsets = ms(b)
            nσ = length(σsets)
            for i in 0:(length(field) ÷ nσ - 1)
                entries = field[(i * nσ + 1):((i + 1) * nσ)]
                vals = [entries[j] / 2^count(==(2), σsets[j]) for j in eachindex(σsets)]
                @test all(==(vals[1]), vals)
            end
        end
    end
end

# Spec section 7, rule 3. Restricted: σ below the floor gives the outputs at the floor; oracle the
# spec's Libxc values, (a) 1e-6. Polarized σ = 0: σ_tot = 2σ_floor, equal to restricted n = 0.1 at
# 2σ_floor; bound (b) c·eps·N, c = 1, N = N_B = 2500 roundings (`N_B` of P86Reference).
@testitem "P86 thresholds rule 3" setup = [P86Reference] begin
    using .P86Reference: reldiff, N_B
    f = p86_c()
    fl = f.thresholds.sigma_floor
    ref = xc_derivatives(f, Val(2), 1.0e-11, fl)
    for σ in (0.0, 0.5e-40, 1.0e-40)
        @test xc_derivatives(f, Val(2), 1.0e-11, σ) == ref
    end
    @test xc_derivatives(f, Val(2), 1.0e-11, 1.5e-40) != ref
    @test reldiff(ref.e / 1.0e-11, -0.00013985330759581474) <= 1.0e-6
    @test reldiff(ref.vsigma, 7.737864930956975e11) <= 1.0e-6
    @test reldiff(ref.v2sigma2, -1.9279811136553847e44) <= 1.0e-6
    p = xc_derivatives(f, Val(2), (0.05, 0.05), (0.0, 0.0, 0.0))
    r = xc_derivatives(f, Val(2), 0.1, 2 * fl)
    @test abs(p.v2sigma2[1] - r.v2sigma2) <= N_B * eps() * abs(r.v2sigma2)
    @test reldiff(p.v2sigma2[1], -1.3632885798527912e19) <= 1.0e-6
end

# Spec section 7, rules 4 and 5, and Review Focus 1 and 2. Oracles as each line states.
@testitem "P86 thresholds rules 4 and 5" setup = [P86Reference, PerEntry] begin
    using .P86Reference: reldiff, allfinite, N_B
    f = p86_c()
    fl = f.thresholds.sigma_floor
    # Rule 4 on u₋ of the raised channel: the BigFloat values with u₋ = 2n_β/n_r (spec), (a) 1e-6.
    σ = (1.0e-2, 0.0, 0.0)
    for (nα, vβ, ββ) in ((5.0, -0.30657542811738675, 5.015841923268869e8), (9.0, -0.32619233707710726, 4.3925198630299187e8), (9.1, nothing, 0.0031540792251060095))
        r = xc_derivatives(f, Val(2), (nα, 0.0), σ)
        isnothing(vβ) || @test reldiff(r.vrho[2], vβ) <= 1.0e-6
        @test reldiff(r.v2rho2[3], ββ) <= 1.0e-6
        @test PerEntry.entries_ok(f, Val(2), (nα, 0.0), σ)
    end
    r = xc_derivatives(f, Val(2), (100.0, 0.0), σ)
    @test reldiff(r.vrho[2], -0.4107289050872864) <= 1.0e-6
    @test reldiff(r.v2rho2[3], 4.825257958523852e-4) <= 1.0e-6
    # Rule 5: σ_tot = 0 is raised to the floor; every output finite, vsigma_αα the σ → 0 limit
    # C/n^(4/3) (spec section 4), (a) 1e-6.
    for s in ((1.0e-4, -1.0e-4, 1.0e-4), (fl, -fl, fl))
        r = xc_derivatives(f, Val(2), (0.05, 0.05), s)
        @test allfinite(r)
        @test reldiff(r.vsigma[1], 0.08895894153329374) <= 1.0e-6
        @test reldiff(r.e / 0.1, -0.05343959008305953) <= 1.0e-6
    end
    # Review Focus 1: restricted n = 0.1 at the floor; oracle `exact_spec`, which agrees with the
    # closed forms of section 4 (spec values) to their 16 printed digits; bound (b) c·eps·N, c = 1,
    # N = N_B.
    r = xc_derivatives(f, Val(2), 0.1, fl)
    for (name, v) in ((:v2sigma2, -1.9279811990561735e19), (:vsigma, 0.08895894153329376))
        x = PerEntry.exact_entry(f, Val(2), (0.1, fl), name)
        @test PerEntry.agrees(v, x, 16)
        @test abs(getfield(r, name) - x) <= N_B * eps() * abs(x)
    end
    # Orders 3 and 4 at the floor: the per-entry check (1e-6, the user's floor); never NaN.
    for K in (3, 4)
        @test PerEntry.entries_ok(f, Val(K), 0.1, fl)
        @test PerEntry.entries_ok(f, Val(K), (0.05, 0.05), (fl, -fl, fl))
        rk = xc_derivatives(f, Val(K), (0.05, 0.05), (1.0e-4, -1.0e-4, 1.0e-4))
        @test !any(x -> any(isnan, P86Reference.flat(x)), values(rk))
    end
end

# Spec section 7, Limits: the large-Φ form. Points A and B (Float64) and C (Float32): the spec's
# BigFloat values, (a) 1e-6 relative in Float64; in Float32 the bound (b) of the form, |L|·eps(Float32)
# for the rounding of L (spec) plus 8·3 roundings at order 2, c = 1: (104.5 + 24)·eps(Float32).
@testitem "P86 at large Φ" setup = [P86Reference, PerEntry] begin
    using .P86Reference: reldiff, outputs6, allfinite
    f = p86_c()
    A = xc_derivatives(f, Val(2), 1.0e-14, 5.05550659631582e-27)
    @test reldiff(outputs6(A, 1.0e-14), (-1.4550661477188714e-5, -1.9356081466151556e-5, -1.1009093630769286e-306, -6.385019617074702e8, -9.5668748417946e-290, 8.122582907838677e-278)) <= 1.0e-6
    B = xc_derivatives(f, Val(2), 0.01, 240.34589001480677)
    @test reldiff(outputs6(B, 0.01), (-0.03798065641004775, -0.044243177290180805, -1.134694836380258e-303, -0.6743334520563177, -9.65194057838652e-299, 1.6594567878347273e-303)) <= 1.0e-6
    @test PerEntry.entries_ok(f, Val(3), 1.0e-14, 5.05550659631582e-27)
    @test PerEntry.entries_ok(f, Val(3), 0.01, 240.34589001480677)
    g = p86_c(Float32)
    C = xc_derivatives(g, Val(2), 1.0f-6, 4.1383055f-10)
    want = (-0.004747230603684841, -0.006057958304098157, -4.468952731380406e-35, -1634.0939033157792, -4.950339048706132e-27, 5.0743650193092994e-24)
    @test reldiff(Float64.(outputs6(C, Float64(1.0f-6))), want) <= (104.5 + 24) * eps(Float32)
    # Beyond the window the term is below floatmin in every entry: its σ entries are 0 and the
    # other entries are those of `lda_c_pz` at the same density, (a) 1e-6.
    for n in (1.0e-14, 0.01), K in 0:3
        r = xc_derivatives(f, Val(K), n, 1.0e10)
        @test allfinite(r)
        K >= 1 && @test iszero(r.vsigma)
        @test reldiff(r.e, xc_derivatives(lda_c_pz(), Val(0), n).e) <= 1.0e-6
    end
    # `fast_exp` stays in its domain: the default path raises its argument to −50.
    @test PureXC._p86_phi_split(Float64) == 50
end

# Spec section 7, Float32: the thresholds converted, rule 4 above 2e-15/eps(Float32), and the order-2
# output range at the σ floor. Oracles as each line states.
@testitem "P86 Float32" setup = [P86Reference, PerEntry] begin
    using .P86Reference: allfinite
    g = p86_c(Float32)
    fl = g.thresholds.sigma_floor
    # v2sigma2 at σ = floatmin(Float32) exceeds floatmax(Float32) below n ≈ 7.7e-10: −Inf there,
    # finite above (exact values of section 7: −5.6e40 at 1e-10, −1.78e38 at 1e-9).
    @test xc_derivatives(g, Val(2), 1.0f-10, fl).v2sigma2 == -Inf32
    @test isfinite(xc_derivatives(g, Val(2), 1.0f-9, fl).v2sigma2)
    @test PerEntry.entries_ok(g, Val(2), 1.0f-9, fl)
    # The other order-2 outputs at the floor stay in range at n = 1e-14.
    r = xc_derivatives(g, Val(2), 1.0f-14, fl)
    @test isfinite(r.v2rho2) && isfinite(r.v2rhosigma)
    # Rule 4 replaces the factor of a raised channel above n_r = 2e-15/eps(Float32) ≈ 1.7e-8.
    @test PerEntry.entries_ok(g, Val(1), (1.0f-7, 0.0f0), (1.0f-20, 0.0f0, 0.0f0))
    @test PerEntry.entries_ok(g, Val(1), (1.0f-9, 0.0f0), (1.0f-20, 0.0f0, 0.0f0))
    for x in PerEntry.control_inputs(g, Float32), K in 0:3
        @test PerEntry.entries_ok(g, Val(K), x...)
    end
end

# Float32 order 1, polarized, one channel empty (raised to n_thr) and σ_tot raised to the floor: for
# n in about [2.6e-3, 9.3e-3] the flag of `_p86_flag` takes these points to `_p86_scaled`, where the
# shift 2^M of the gradient term is near floatmax(Float32) and σ_tot near floatmin(Float32). Point
# and array path: every output finite on 4000 log-spaced n in [1e-12, 1e4] at four σ (three at or below
# the floor, 1e-20 above it), the array equal to the point outputs; per entry against BigFloat (bound
# (b) of `PerEntry`) at every 100th grid point for each σ, at every grid point in [2e-3, 1.2e-2] for
# σ = 0, and at n = 2^−8, σ_αα = 1e-40.
@testitem "p86_c(Float32) order 1 at an empty channel and σ at the floor" setup = [P86Reference, PerEntry] begin
    using .P86Reference: allfinite
    f = p86_c(Float32)
    @test allfinite(xc_derivatives(f, Val(1), (0.00390625f0, 0.0f0), (1.0f-40, 0.0f0, 0.0f0)))
    @test PerEntry.entries_ok(f, Val(1), (0.00390625f0, 0.0f0), (1.0f-40, 0.0f0, 0.0f0))
    ns = Float32.(exp10.(range(-12, 4; length = 4000)))
    for s in (0.0f0, 1.0f-40, floatmin(Float32), 1.0f-20), a in (true, false)
        ρ = a ? vcat(ns', zeros(Float32, 1, length(ns))) : vcat(zeros(Float32, 1, length(ns)), ns')
        σ = a ? vcat(fill(s, 1, length(ns)), zeros(Float32, 2, length(ns))) : vcat(zeros(Float32, 2, length(ns)), fill(s, 1, length(ns)))
        out = xc_evaluate!(xc_outputs(f, Val(1), ρ, σ), f, Val(1), ρ, σ)
        nonfinite = 0
        unequal = 0
        for j in eachindex(ns)
            r = xc_derivatives(f, Val(1), (ρ[1, j], ρ[2, j]), (σ[1, j], σ[2, j], σ[3, j]))
            nonfinite += !allfinite(r) + !all(nm -> all(isfinite, view(out[nm], :, j)), keys(out))
            unequal += !all(nm -> isequal(vec(out[nm][:, j]), [P86Reference.flat(r[nm])...]), keys(out))
        end
        @test nonfinite == 0
        @test unequal == 0
        for (j, n) in pairs(ns)
            (iszero(s) && 2.0f-3 <= n <= 1.2f-2) || j % 100 == 0 || continue
            @test PerEntry.entries_ok(f, Val(1), (ρ[1, j], ρ[2, j]), (σ[1, j], σ[2, j], σ[3, j]))
        end
    end
end

# The parameter gradient (D4): each parameter a Taylor variable gives ∂e/∂p exactly; oracle the
# same functional in BigFloat with the same Taylor{BigFloat} parameter. Bound (b): c·eps·N relative
# to |∂e/∂p| + |e|, c = 1, N = N_B = 2500 (`N_B` of P86Reference).
@testitem "p86_c parameter gradients" setup = [P86Reference] begin
    using .P86Reference: N_B
    using PureTaylor
    names = (:a, :b, :α, :β, :γ, :δ, :ftilde)
    build(T, i, v) = begin
        d = p86_c(PureTaylor.value(v) isa BigFloat ? BigFloat : Float64)
        ps = map(n -> getfield(d, n), names)
        ps = Base.setindex(ps, v, i)
        PureXC.P86Correlation{typeof(v)}(ps..., d.pz, d.thresholds)
    end
    for i in eachindex(names)
        p64 = getfield(p86_c(), names[i])
        v = variable(Val(1), Val(1), Val(1), p64)
        vb = variable(Val(1), Val(1), Val(1), big(p64))
        f, fb = build(Float64, i, v), build(BigFloat, i, vb)
        for x in ((0.01, 1.0e-3), (1.0, 0.5), ((0.006, 0.004), (2.5e-4, 1.5e-4, 1.5e-4)), ((0.6, 0.4), (0.15, 0.1, 0.08)))
            e = energy_density(f, x...)
            eb = energy_density(fb, map(y -> y isa Tuple ? big.(y) : big(y), x)...)
            @test e isa Taylor
            d, db = PureTaylor.coefficient(e, (1,)), PureTaylor.coefficient(eb, (1,))
            @test abs(d - db) <= N_B * eps() * (abs(db) + abs(PureTaylor.value(eb)))
            @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= N_B * eps() * abs(PureTaylor.value(eb))
        end
    end
    # Far out in Φ, where the exponent of the gradient term is −15091, −2276, −473 and −121, below the domain of `fast_exp`: the term is 0 to every digit of the
    # energy, which is that of the uniform gas. Bound (b), as above.
    for T in (Float64, Float32), (n, σ) in (T === Float64 ? ((1.0e-4, 1.0), (1.0e-10, 1.0e-16)) : ((1.0f-6, 1.0f-8), (1.0f-12, 4.0f-24)))
        d, D = p86_c(T), p86_c(BigFloat)
        rest = names[2:end]
        v, vb = variable(Val(1), Val(1), Val(1), d.a), variable(Val(1), Val(1), Val(1), big(d.a))
        f = PureXC.P86Correlation{typeof(v)}(v, map(x -> getfield(d, x), rest)..., d.pz, d.thresholds)
        fb = PureXC.P86Correlation{typeof(vb)}(vb, map(x -> big(getfield(d, x)), rest)..., D.pz, PureXC._thresholds_in(BigFloat, d.thresholds))
        e, eb = energy_density(f, n, σ), energy_density(fb, big(n), big(σ))
        tol = N_B * eps(T) * abs(PureTaylor.value(eb))
        @test abs(PureTaylor.value(e) - PureTaylor.value(eb)) <= tol
        @test abs(PureTaylor.coefficient(e, (1,)) - PureTaylor.coefficient(eb, (1,))) <= tol
    end
    @test_throws "xc: xc_derivatives needs a functional whose number type is not a Taylor" xc_derivatives(build(Float64, 1, variable(Val(1), Val(1), Val(1), 0.001667)), Val(1), 0.3, 0.1)
end

# Per-entry accuracy (`PerEntry.entries_ok`: 1e-6 relative in Float64, the user's floor; the
# Float32 bound of `float32_bound`, (b)) at densities over the domain, restricted and at splits, at σ
# of 0, the floor and Φ ∈ {0.01, 1, 30, 60, 800} (Φ > 50: the second form), orders 0 to 3.
@testitem "p86_c per entry at orders 0 to 3" setup = [P86Reference, PerEntry] begin
    using .P86Reference: sigma_at_phi, split_sigma
    for T in (Float64, Float32)
        P = exponent(PureXC._gga_density_max(T, Val(3)))
        ns = T[1.0e-15, 1.0e-10, 1.0e-5, 0.3, 50, ldexp(one(T), P ÷ 2), ldexp(one(T), P)]
        f = p86_c(T)
        for n in ns, φ in (0, 0.01, 1, 30, 60, 800), K in 0:3
            σ = iszero(φ) ? zero(T) : T(sigma_at_phi(n, φ))
            isfinite(σ) || continue
            @test PerEntry.entries_ok(f, Val(K), n, σ)
            for ρ in ((n / 2, n / 2), (n * 3 / 4, n / 4), (n, zero(T)), (n - T(1.0e-6) * n, T(1.0e-6) * n))
                # σ_αα, σ_ββ in proportion to the squares of the channels, parallel gradients.
                a, b = big(ρ[1]) / n, big(ρ[2]) / n
                s = split_sigma(T, σ, a, b)
                @test PerEntry.entries_ok(f, Val(K), ρ, s)
            end
        end
    end
end

# The same at order 4, Float64 and Float32. Runs only with PUREXC_SWEEP=1.
@testitem "p86_c per entry at order 4" tags = [:sweep] setup = [P86Reference, PerEntry] begin
    using .P86Reference: sigma_at_phi, split_sigma
    for T in (Float64, Float32)
        f = p86_c(T)
        for K in 4:4
            P = exponent(PureXC._gga_density_max(T, Val(K)))
            for n in T[1.0e-15, 1.0e-5, 0.3, ldexp(one(T), P)], φ in (0, 1, 60)
                σ = iszero(φ) ? zero(T) : T(sigma_at_phi(n, φ))
                isfinite(σ) || continue
                @test PerEntry.entries_ok(f, Val(K), n, σ)
                a, b = big(3) / 4, big(1) / 4
                s = split_sigma(T, σ, a, b)
                @test PerEntry.entries_ok(f, Val(K), (n * 3 / 4, n / 4), s)
            end
        end
    end
end

# The domain: n_max of the GGA family; no gradient limit. `_gga_domain_ok` agrees with
# `_check_inputs` at each point.
@testitem "p86_c domain limits" setup = [P86Reference] begin
    using .P86Reference: allfinite
    for T in (Float32, Float64), K in 0:3
        f = p86_c(T)
        n = PureXC._gga_density_max(T, Val(K))
        g = floatmax(T)
        for (ρ, σ) in ((n, zero(T)), (n, g), ((n / 2, n / 2), (g, zero(T), g)), (T(1.0e-15), g), ((T(1.0e-15), T(1.0e-15)), (g, -g, g)))
            @test PureXC._inputs_ok(f, Val(K), ρ, σ)
            @test isnothing(PureXC._check_inputs(f, Val(K), ρ, σ))
            @test !any(x -> any(isnan, P86Reference.flat(x)), values(xc_derivatives(f, Val(K), ρ, σ)))
        end
        for (ρ, σ) in ((nextfloat(n), zero(T)), ((n, n), (zero(T), zero(T), zero(T))))
            @test !PureXC._inputs_ok(f, Val(K), ρ, σ)
            @test_throws "xc: total density" xc_derivatives(f, Val(K), ρ, σ)
        end
    end
end

@testitem "p86_c result types" begin
    r = @inferred xc_derivatives(p86_c(Float32), Val(3), (0.3f0, 0.1f0), (0.02f0, 0.005f0, 0.01f0))
    @test all(x -> x isa Tuple{Vararg{Float32}}, values(r)[2:end]) && r.e isa Float32
    @test (@inferred xc_derivatives(p86_c(Float32), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float32
    @test (@inferred xc_derivatives(p86_c(), Val(2), 0.3f0, 0.02f0)).v2sigma2 isa Float64
    @test (@inferred energy_density(p86_c(BigFloat), (big(0.3), big(0.1)), (big(0.02), big(0.005), big(0.01)))) isa BigFloat
end

@testitem "p86_c allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float32, Float64)
        f = p86_c(T)
        ρ, σ = T(0.3), T(0.02)
        ρp, σp = (T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01))
        xc_derivatives(f, Val(2), ρ, σ)
        xc_derivatives(f, Val(2), ρp, σp)
        @test (@test_noalloc xc_derivatives(f, Val(2), ρ, σ)) isa NamedTuple
        @test (@test_noalloc xc_derivatives(f, Val(2), ρp, σp)) isa NamedTuple
        for (ρa, σa) in ((fill(T(0.3), 4), fill(T(0.02), 4)), (repeat([T(0.3), T(0.1)], 1, 4), repeat([T(0.02), T(0.005), T(0.01)], 1, 4)))
            out = xc_outputs(f, Val(2), ρa, σa)
            xc_evaluate!(out, f, Val(2), ρa, σa)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), ρa, σa)) isa NamedTuple
        end
    end
end

# The array call equals the point calls (==), also at points that take the second evaluation (large
# Φ, and a tiny term at the largest density), through the flag of the default path.
@testitem "p86_c array call at flagged points" begin
    for T in (Float64, Float32), K in 0:2
        f = p86_c(T)
        nmax = PureXC._gga_density_max(T, Val(K))
        ρ = T[0.3, 1.0e-14, 0.01, nmax, 1.0e-3]
        σ = T[0.02, 5.05550659631582e-27, 240.34589001480677, floatmin(T), 0.01]
        out = xc_outputs(f, Val(K), ρ, σ)
        xc_evaluate!(out, f, Val(K), ρ, σ)
        for j in eachindex(ρ)
            r = xc_derivatives(f, Val(K), ρ[j], σ[j])
            for name in keys(r)
                @test out[name][1, j] === getfield(r, name)
            end
        end
        flags = map(j -> last(PureXC._derivatives_default(PureXC._functional_in(f, T, PureXC._evaluation_type(f, T, Val(K))), Val(K), ρ[j], σ[j])), eachindex(ρ))
        @test !flags[1]
        @test flags[3]
    end
end

# The seed scales: the densities as the ζ-LDAs seed them, σ_tot (each σ component) at the raised
# σ_tot. Exact: maxima, minima and sums of the given numbers.
@testitem "seed scales of p86_c" begin
    f = p86_c()
    @test PureXC._seed_scales(f, Val(2), (0.25, 0.0), (0.02, 0.0, 0.0)) == (0.25 + 1.0e-15, 2.0e-15, 0.02, 0.02, 0.02)
    @test PureXC._seed_scales(f, Val(2), 0.5, 0.0) == (0.5, f.thresholds.sigma_floor)
    @test PureXC._seed_scales(f, Val(2), (0.25, 0.25), (0.01, -0.01, 0.01)) == (0.5, 0.5, f.thresholds.sigma_floor, f.thresholds.sigma_floor, f.thresholds.sigma_floor)
end

@testitem "p86_c widens to its default" begin
    f = p86_c(Float32)
    w = PureXC._widened(f, Float64)
    @test (w.a, w.β, w.ftilde, w.pz.U) === (p86_c().a, p86_c().β, p86_c().ftilde, p86_c().pz.U)
    @test w.thresholds == PureXC._thresholds_in(Float64, f.thresholds)
    g = PureXC.P86Correlation{Float32}(0.0017f0, f.b, f.α, f.β, f.γ, f.δ, f.ftilde, f.pz, f.thresholds)
    @test PureXC._widened(g, Float64).a == Float64(0.0017f0)
end

# Rule 4 is strict on u± formed from the channels (`_zeta_parts`). With ε_ζ = 1e-6, at (1000, b) with
# u₋ = 2n_β/n_r rounding to ε_ζ exactly, both factors of u₋ (in f(ζ) and in d(ζ)) are kept: the
# outputs equal those of the functional with ε_ζ one double lower, where u₋ is above it and every
# factor is kept as well, up to the rounding of its seeds (which depend on ε_ζ), bound (b) c·eps·N
# per entry, c = 1, N = N_B = 2500 roundings; one double below the tie the factors of the first are
# replaced and the outputs differ beyond that bound.
@testitem "P86 ζ-factor kept at u± = ε_ζ" setup = [P86Reference] begin
    using .P86Reference: N_B
    d = p86_c()
    t = d.thresholds
    build(z) = PureXC.P86Correlation{Float64}(d.a, d.b, d.α, d.β, d.γ, d.δ, d.ftilde, d.pz, PureXC.Thresholds{Float64}(t.density, t.sigma, z, t.sigma_floor))
    z = 1.0e-6
    f, g = build(z), build(prevfloat(z))
    u(a, b) = 2 * (b + 0.0) / (a + b)
    function tie(a)
        b = z * a / (2 - z)
        for _ in 1:64
            u(a, b) == z && break
            b = u(a, b) < z ? nextfloat(b) : prevfloat(b)
        end
        return b
    end
    a = 1000.0
    b = tie(a)
    @test u(a, b) == z
    @test u(a, prevfloat(b)) < z
    σ = (4.0e7, 0.0, 0.0)
    flat(r) = collect(Iterators.flatten(map(x -> x isa Tuple ? x : (x,), values(r))))
    close(p, q) = all(abs.(p .- q) .<= N_B * eps() .* abs.(q))
    @test close(flat(xc_derivatives(f, Val(2), (a, b), σ)), flat(xc_derivatives(g, Val(2), (a, b), σ)))
    @test close(flat(xc_derivatives(f, Val(2), (b, a), reverse(σ))), flat(xc_derivatives(g, Val(2), (b, a), reverse(σ))))
    @test !close(flat(xc_derivatives(f, Val(2), (a, prevfloat(b)), σ)), flat(xc_derivatives(g, Val(2), (a, prevfloat(b)), σ)))
end

# The building blocks: C(n) of (E2) at r_s against the spec formula in BigFloat, (b) c·eps·N with
# c = 1 and N = 20 roundings; d(ζ) of (E4) at ζ = 0 and ±1, exact (d(0) = 1, d(±1) = 2^(1/3) to one
# rounding of the square root, c = 1, N = 2); the default seeds are those of `_seed_scales`, exact;
# the energy density of the series path (`_energy_density`, which `energy_density` of a functional
# with a `Taylor` parameter evaluates) at Φ > 50 takes the logarithmic form, against the spec's
# BigFloat zk at point B, (a) 1e-6.
@testitem "p86_c building blocks" setup = [P86Reference] begin
    using .P86Reference: DECIMALS, reldiff
    f = p86_c()
    a, b, α, β, γ, δ, _ = map(s -> parse(BigFloat, s), DECIMALS)
    for rs in (0.01, 1.0, 62.0)
        C = a + (b + α * rs + β * rs^2) / (1 + γ * rs + δ * rs^2 + 10000 * β * rs^3)
        @test abs(PureXC._p86_C(f, rs) - C) <= 20 * eps() * C
    end
    ε = f.thresholds.zeta
    @test PureXC._p86_d(1.0, 1.0, ε) == 1
    @test abs(PureXC._p86_d(2.0, 0.0, ε) - cbrt(big(2))) <= 2 * eps() * cbrt(big(2))
    @test PureXC._default_seed_scales(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01)) == PureXC._seed_scales(f, Val(2), (0.3, 0.1), (0.02, 0.005, 0.01))
    @test reldiff(PureXC._energy_density(f, 0.01, 240.34589001480677) / 0.01, -0.03798065641004775) <= 1.0e-6
end

# Per entry (`PerEntry.entries_ok`: 1e-6 in Float64, the user's floor; `float32_bound` in Float32,
# (b)) over the PBE sweep points (`sweep_points` of PBEReference: n = 2^p for p ∈ {−20} ∪ 0:16:P ∪
# {5, P} up to n_max = 2^P and 1e-12, at the splits of `_lda_density_max` and near ε_ζ), each at
# σ_tot of 0 and at Φ = 1 and Φ = 60 (the second form), split between the channels in proportion to
# the squares of their densities (`p86_sweep_sigma`), orders 0 to 3.
@testitem "p86_c over the PBE sweep points at orders 0 to 3" setup = [P86Reference, PBEReference, PerEntry] begin
    using .P86Reference: p86_sweep
    p86_sweep(0:3, (x...) -> (@test PerEntry.entries_ok(x...)), PBEReference.sweep_points)
end

# The same at order 4. Runs only with PUREXC_SWEEP=1.
@testitem "p86_c over the PBE sweep points at order 4" tags = [:sweep] setup = [P86Reference, PBEReference, PerEntry] begin
    using .P86Reference: p86_sweep
    p86_sweep(4:4, (x...) -> (@test PerEntry.entries_ok(x...)), PBEReference.sweep_points)
end
