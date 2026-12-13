# vrho_β of TPSS correlation past rule 7's switch (spec `mgga/mgga_c_tpss.md`, rule 7), from the
# formulas of TPSS (Tao, Perdew, Staroverov and Scuseria, Phys. Rev. Lett. 91, 146401, 2003) with
# PBE correlation and PW92 (the `lda_c_pw_mod` constants), in 512-bit BigFloat, independent of
# PureXC's source. Not run by the test suite.
#
#     julia --project=PureXC/test PureXC/test/scans/tpss_c_rule7_switch.jl
#
# At (n_α, n_β = n_thr), σ_αα = 0.1·n_α^(8/3), σ_αβ = 0, σ_ββ = σ_thr², τ_α = 2τ^W_α, τ_β = τ_thr,
# with the β channel's ε_β term screened (rule 9), it prints vrho_β (a central difference in n_β of
# step 1e-40·n_β) at n_α ∈ {9.0, 9.007, 9.008, 9.1, 20, 100, 1000} for three readings of the
# replacement of (1 − ζ)^p by ε_ζ^p where u₋ = 2n_β/n < ε_ζ:
#
#   rule 7     φ and f of PBE with (1 − ζ)^(2/3) and (1 − ζ)^(4/3) replaced; the factor 1 − ζ of
#              1 − ζ⁴ = (1 − ζ)(1 + ζ)(1 + ζ²) kept (PureXC; `gga/gga_c_pbe.md` rule 4)
#   with 1−ζ⁴  as rule 7, and the factor 1 − ζ of 1 − ζ⁴ replaced by ε_ζ as well
#   none       no replacement (the formula)
#
# next to PureXC's vrho_β at the same inputs. Then, at n_α = 20, it fits the formula's vrho_β over
# n_β = 1e-27, 1e-26, …, 1e-15 by least squares in the terms n_β^(−1/3), 1, n_β^(1/3), n_β^(2/3) and
# prints the coefficients A of n_β^(−1/3) and B of 1 and the largest residual. Measured: rule 7
# reproduces PureXC's values (−0.34864441279806657 at n_α = 20); the formula's vrho_β is
# 0.0012372834666939·n_β^(−1/3) − 0.34864441279805 (residual 9.4e-19), so B is PureXC's value;
# "with 1−ζ⁴" is lower by 0.199 (n_α = 9.008) to 0.281 (n_α = 1000).

module TPSSCRule7Switch

    using StrictMode: @strict_policy

    setprecision(BigFloat, 512)
    const B = BigFloat
    const EPSZ = B(eps(Float64))
    const PW = (  # A, α₁, β₁, β₂, β₃, β₄ of ε₀, ε₁ and −α_c
        (B("0.0310907"), B("0.21370"), B("7.5957"), B("3.5876"), B("1.6382"), B("0.49294")),
        (B("0.01554535"), B("0.20548"), B("14.1189"), B("6.1977"), B("3.3662"), B("0.62517")),
        (B("0.0168869"), B("0.11125"), B("10.357"), B("3.6231"), B("0.88026"), B("0.49671")),
    )
    G(rs, (A, a1, b1, b2, b3, b4)) = -2A * (1 + a1 * rs) * log1p(1 / (2A * (b1 * sqrt(rs) + b2 * rs + b3 * rs^B(1.5) + b4 * rs^2)))
    const FZ20 = 4 / (9 * (cbrt(B(2)) - 1))
    const GAMMA = (1 - log(B(2))) / B(π)^2
    const BETA = B(0.06672455060314922)

    # PBE correlation per electron at density n and σ, from (1 ± ζ)^(2/3) (`p23`), (1 ± ζ)^(4/3) (`p43`),
    # ζ⁴ and 1 − ζ⁴.
    function pbe_eps(n, σ, p23, p43, z4, omz4)
        rs = cbrt(3 / (4 * B(π) * n))
        f = (p43[1] + p43[2] - 2) / (2 * cbrt(B(2)) - 2)
        g0, g1, ac = G(rs, PW[1]), G(rs, PW[2]), -G(rs, PW[3])
        e = g0 + ac * f / FZ20 * omz4 + (g1 - g0) * f * z4
        φ = (p23[1] + p23[2]) / 2
        t2 = B(π) * σ / (16 * φ^2 * cbrt(3 * B(π)^2 * n) * n^2)
        A = (BETA / GAMMA) / expm1(-e / (GAMMA * φ^3))
        y = A * t2
        return e + GAMMA * φ^3 * log1p((BETA / GAMMA) * t2 * (1 + y) / (1 + y + y^2))
    end

    # PBE correlation of the channels (na, nb) at σ_tot under a reading (:rule7, :omz4 or :none).
    function pbe(na, nb, σ, reading)
        n = na + nb
        um, up = 2nb / n, 2na / n
        ζ = (na - nb) / n
        small = reading !== :none && um < EPSZ
        u23 = small ? EPSZ^(B(2) / 3) : um^(B(2) / 3)
        u43 = small ? EPSZ^(B(4) / 3) : um^(B(4) / 3)
        omz4 = (small && reading === :omz4 ? EPSZ : um) * up * (1 + ζ^2)
        return pbe_eps(n, σ, (up^(B(2) / 3), u23), (up^(B(4) / 3), u43), ζ^4, omz4)
    end

    # One fully polarized channel, ε_σ at ζ = 1 exactly (rule 8).
    pbe_channel(n, σ) = pbe_eps(n, σ, (cbrt(B(4)), B(0)), (cbrt(B(16)), B(0)), B(1), B(0))

    # n·ε^rev·(1 + d·ε^rev·z³) with the β term screened: ε^rev = ε^PBE(1 − z²) + (1 + C)z²(n_α/n)·
    # min(ε^PBE − ε_α, 0), C = C(ζ, 0) of TPSS (σ_αβ = 0 and σ_ββ at the floor give ξ² = 0 to 1e-60).
    function energy(na, nb, σa, σb, τa, τb, reading)
        n = na + nb
        σ = σa + σb
        e = pbe(na, nb, σ, reading)
        ζ = (na - nb) / n
        C = B("0.53") + B("0.87") * ζ^2 + B("0.50") * ζ^4 + B("2.26") * ζ^6
        z = σ / (8n * (τa + τb))
        erev = e * (1 - z^2) + (1 + C) * z^2 * (na / n) * min(e - pbe_channel(na, σa), 0)
        return n * erev * (1 + B("2.8") * erev * z^3)
    end

    function vrho_beta(na, nb, reading)
        σa = B(0.1) * na^(B(8) / 3)
        τa = 2 * σa / (8na)
        h = nb * B(10)^-40
        g(x) = energy(na, x, σa, B(1.0000000000000052e-40), τa, B(1.0e-20), reading)
        return (g(nb + h) - g(nb - h)) / 2h
    end

    # A research script: the policy is recorded, not checked.
    @strict_policy (:typestable, :noboxing) check = false

end

using PureXC, Printf
using .TPSSCRule7Switch: B, vrho_beta

const NAS = (9.0, 9.007, 9.008, 9.1, 20.0, 100.0, 1000.0)
f = tpss_c()
@printf("%8s %24s %24s %24s %24s\n", "n_α", "rule 7", "with 1−ζ⁴", "none", "PureXC")
for na in NAS
    σ = 0.1 * na^(8 / 3)
    jl = xc_derivatives(f, Val(1), (na, 0.0), (σ, 0.0, 0.0), (2 * σ / (8na), 0.0)).vrho[2]
    v = map(r -> Float64(vrho_beta(B(na), B(1.0e-15), r)), (:rule7, :omz4, :none))
    @printf("%8g %24.17g %24.17g %24.17g %24.17g\n", na, v..., jl)
end

nbs = B(10) .^ (-27:-15)
vs = [vrho_beta(B(20), nb, :none) for nb in nbs]
M = hcat(nbs .^ (-B(1) / 3), ones(B, length(nbs)), nbs .^ (B(1) / 3), nbs .^ (B(2) / 3))
c = M \ vs
@printf("n_α = 20, formula: vrho_β = %.14g·n_β^(−1/3) %+.14g + …, largest residual %.2g\n", c[1], c[2], maximum(abs.(M * c .- vs)))
