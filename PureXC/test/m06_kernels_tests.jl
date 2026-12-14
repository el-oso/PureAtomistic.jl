# The kernels shared by the M06 functionals (`mgga/mgga_x_m06_l.md`, `mgga/mgga_c_m06_l.md`,
# `mgga/hyb_mgga_x_m06_2x.md`, `mgga/mgga_c_m06_2x.md`) and the uniform-gas energies of (C8).

@testmodule M06KernelsReference begin
    using PureXC
    using PureXC.PureTaylor: variable, value

    # e_σσ^UEG = n_σ G(r_s(n_σ); set 1) and e_αβ^UEG = n ε_c(r_s(n), ζ) − e_αα^UEG − e_ββ^UEG of (C8),
    # as written (the difference), for the 256-bit BigFloat reference.
    function same_c8(pw, n)
        rs = PureXC._seitz_radius(n)
        return n * PureXC._pw92_G(rs, PureXC.fast_sqrt(rs), pw.params[2])
    end
    function opposite_c8(pw, a, b)
        n = a + b
        ζ, up, um = PureXC._zeta_parts(a, b)
        return n * PureXC._pw92_eps(pw, PureXC._seitz_radius(n), ζ, value(up), value(um)) - same_c8(pw, a) - same_c8(pw, b)
    end

    # f at (a, b) as a series to order 2 in both channels (unit seeds), in the type of a and b.
    pair(f, a, b) = f(variable(Val(2), Val(2), Val(1), a), variable(Val(2), Val(2), Val(2), b))
    single(f, a) = f(variable(Val(1), Val(2), Val(1), a))

    # Every coefficient of `got` within `tol` of its own exact value in `want`; exact zeros `== 0`.
    entries_ok(got, want, tol) =
        all(iszero(w) ? iszero(g) : abs(big(g) - w) <= tol * abs(w) for (g, w) in zip(got.c, want.c))
end

# (C8) by the forms without cancellation, against the printed values ((a) 1e-12 relative, the Float64
# rounding of (C8) in 256-bit BigFloat) and, with the gradient and the Hessian in both channels,
# against (C8) as written in 256-bit BigFloat, each entry within 1e-6 of its own exact value; at
# (1000, 1e-12) the plain difference in Float64 loses 3.8e-2 (value), 0.37 (gradient) and 8.7e-2
# (Hessian).
@testitem "M06 uniform-gas energies" setup = [M06KernelsReference] begin
    using .M06KernelsReference: same_c8, opposite_c8, pair, single, entries_ok
    pw, pwb = lda_c_pw_mod(), lda_c_pw_mod(BigFloat)
    εζ = pw.thresholds.zeta
    same(n) = PureXC._ueg_same(pw, n)
    opp(a, b) = PureXC._ueg_opposite(pw, a, b, εζ)
    @test abs(same(0.3) + 0.009748765639745168) <= 1.0e-12 * 0.009748765639745168
    for (a, b, want) in (
            (0.3, 0.1, -0.01072542654270028), (0.5, 0.5, -0.036645854955042446),
            (1.0, 1.0e-8, -3.0854630008173284e-9), (1000.0, 1.0e-12, -6.298914168153506e-13),
        )
        @test abs(opp(a, b) - want) <= 1.0e-12 * abs(want)
    end
    setprecision(BigFloat, 256) do
        for n in (0.3, 1.0e-10, 1.0, 1000.0)
            @test entries_ok(single(same, n), single(m -> same_c8(pwb, m), big(n)), 1.0e-6)
        end
        for (a, b) in ((0.3, 0.1), (0.5, 0.5), (1.0, 1.0e-8), (100.0, 1.0e-11), (1000.0, 1.0e-12))
            want = pair((x, y) -> opposite_c8(pwb, x, y), big(a), big(b))
            @test entries_ok(pair(opp, a, b), want, 1.0e-6)
            # The same function for either labelling of the channels.
            @test entries_ok(pair((x, y) -> opp(y, x), b, a), pair((x, y) -> opposite_c8(pwb, y, x), big(b), big(a)), 1.0e-6)
        end
    end
    # Symmetric in its channels, and zero with one channel empty.
    for (a, b) in ((0.3, 0.1), (1.0, 1.0e-8), (1000.0, 1.0e-12), (0.5, 0.5))
        @test opp(a, b) == opp(b, a)
    end
    @test iszero(opp(0.3, 0.0)) && iszero(opp(0.0, 0.3))
end

# The uniform-gas energies and the shared PW92 difference at the instantiations their `@strict_function`
# declarations list (plain and series of orders 1 to 4, restricted and polarized seeds, Float64 and
# Float32), and form 7 of TPSS, which calls the shared difference, at the same types.
@testitem "M06 uniform-gas energies are type stable, unboxed and allocation-free" tags = [:checks] begin
    using StrictModeTest
    P = PureXC
    d = P._PW92_SIGNATURES
    sigs = vcat(
        [(P._ueg_same, s) for s in d.same], [(P._ueg_opposite, s) for s in d.opposite],
        [(P._pw92_major_difference, s) for s in d.major], [(P._pw92_G_difference, s) for s in d.G],
        [(P._tpss_c_major_difference, s) for s in d.tpss],
        [(g, (Type{T},)) for g in (P._pw92_c43, P._tpss_c_constants) for T in (Float64, Float32)],
    )
    @test length(sigs) == 5 * 18 + 4
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
    @test length(fs) == 3 * length(sigs) && StrictModeTest.StrictMode.nfailures(fs) == 0
end

# The parameters of spec section 6 the kernel values below use.
@testmodule M06KernelParams begin
    const AL = (0.3987756, 0.2548219, 0.3923994, -2.103655, -6.302147, 10.97615, 30.97273, -23.18489, -56.7348, 21.60364, 34.21814, -9.049762)
    const A2X = (0.46, -0.2206052, -0.09431788, 2.164494, -2.556466, -14.22133, 15.55044, 35.98078, -27.22754, -39.24093, 15.22808, 15.22227)
    const DL = (0.6012244, 0.004748822, -0.008635108, -9.308062e-6, 4.482811e-5, 0.0)
    const αX = 0.00186726
    const CSS = (0.5349466, 0.539662, -31.61217, 51.49592, -29.19613)
    const CAB = (0.6042374, 177.6783, -251.3252, 76.35173, -12.55699)
    const DSS = (0.4650534, 0.1617589, 0.1833657, 0.00046921, -0.004990573, 0.0)
    const DAB = (0.3957626, -0.5614546, 0.01403963, 0.0009831442, -0.003577176, 0.0)
    const γSS, γAB, αSS, αAB, CD = 0.06, 0.0031, 0.00515088, 0.00304966, 1.0e-10
    rel(a, b) = abs(big(a) - big(b)) <= 1.0e-13 * abs(big(b))
end

# f(w) of (X4) and its composition: the printed values are the Float64 rounding of the polynomial in
# 256-bit BigFloat, (a) 1e-13; f(1) and f(−1) are the sums of the printed coefficients. The series of
# f through `_scan_through` at orders up to 10 against the same polynomial on a BigFloat series, (b):
# Horner's bound per coefficient, 2·12 eps times that coefficient of Σ|a_i|(|w₀| + δ)^i (12 steps,
# each a product and a sum rounded once).
@testitem "M06 f(w)" setup = [M06KernelParams] begin
    using .M06KernelParams: AL, A2X, rel
    using PureXC.PureTaylor: variable
    f(a, w) = PureXC._m06_poly(a, w)
    @test rel(f(AL, 0.25), 0.4456313534976006) && rel(f(AL, -0.5), 0.3346334189453125) && rel(f(AL, 0.9241), 0.24299337262148385)
    @test rel(f(AL, 1.0), 1.4414029) && rel(f(AL, -1.0), 4.4487931)
    @test rel(f(A2X, 0.25), 0.4143454253721428) && rel(f(A2X, -0.5), 0.5003978848828124) && f(A2X, 0.0) == 0.46
    for a in (AL, A2X), w0 in (-1.0, 0.0, 0.9241), K in 1:10
        got = PureXC._scan_through(w -> f(a, w), variable(Val(1), Val(K), Val(1), w0))
        want = setprecision(BigFloat, 256) do
            f(map(big, a), variable(Val(1), Val(K), Val(1), big(w0)))
        end
        bound = setprecision(BigFloat, 256) do
            f(map(x -> abs(big(x)), a), variable(Val(1), Val(K), Val(1), abs(big(w0))))
        end
        @test all(abs(big(g) - w) <= 24 * eps() * b for (g, w, b) in zip(got.c, want.c, bound.c))
    end
end

# t̃, w and z of (X4): w == 0 at t̃ = K and == 1 at τ = 0; at τ = 10⁶ τ^LSDA within (b) 4 eps of the
# BigFloat w (two sums and one quotient, each rounded once).
@testitem "M06 t̃, w and z" begin
    for T in (Float64, Float32)
        c = PureXC._m06_constants(T)
        @test PureXC._m06_w(c.K, c.K) == 0 && PureXC._m06_w(zero(T), c.K) == 1
        @test PureXC._m06_z(c.K, c.CF) == 2 * c.K - c.CF
        @test PureXC._m06_t(T(3), T(0.5)) == T(1.5)
        t = T(1.0e6) * c.K
        @test PureXC._m06_w(t, c.K) isa T
        want = setprecision(BigFloat, 256) do
            K = big(c.K)
            (K - big(t)) / (K + big(t))
        end
        @test abs(big(PureXC._m06_w(t, c.K)) - want) <= 4 * eps(T) * abs(want)
    end
    @test PureXC._m06_constants(Float64).CF == Float64(setprecision(() -> 3 * cbrt(6 * big(π)^2)^2 / 5, BigFloat, 256))
    @test PureXC._m06_constants(Float64).K == Float64(setprecision(() -> 3 * cbrt(6 * big(π)^2)^2 / 10, BigFloat, 256))
end

# h of (X5) and g of (C4) with the M06-L constants against the Float64 rounding of their formulas in
# 256-bit BigFloat, (a) 1e-13; h(0, 0) and g(0) are exactly d₀ and c₀; γ = 1 + α_x(y + z) at τ = 0,
# σ = 0 (y = 0, z = −C_F) as the inverse of h with d = (1, 0, …).
@testitem "M06 h and g" setup = [M06KernelParams] begin
    using .M06KernelParams: DL, αX, CSS, CAB, DSS, DAB, γSS, γAB, αSS, αAB, rel
    h(α, d, y, z) = PureXC._vs98_h(α, d, y, z)
    @test rel(h(αX, DL, 2.0, 3.0), 0.5797829318097651) && h(αX, DL, 0.0, 0.0) == 0.6012244
    z0 = PureXC._m06_z(0.0, PureXC._m06_constants(Float64).CF)
    @test rel(inv(h(αX, (1.0, 0.0, 0.0, 0.0, 0.0, 0.0), 0.0, z0)), 0.9829788052207279)
    @test rel(PureXC._b97_g(CAB, γAB, 10.0), 5.721497507819331) && rel(PureXC._b97_g(CSS, γSS, 10.0), -1.5699012754882813)
    @test PureXC._b97_g(CAB, γAB, 0.0) == CAB[1] && PureXC._b97_g(CSS, γSS, 0.0) == CSS[1]
    @test rel(h(αSS, DSS, 2.0, 3.0), 1.2576683762138898) && rel(h(αAB, DAB, 4.0, 6.0), -1.7155621576911035)
end

# F_σ of (C7) and D_σ of (C6): F at q = 4, q = 1 and q = 4e-20, (a) 1e-13; above the cut X F
# is 1 with every derivative 0, below it the first derivative is not 0, for the cut of each type;
# D == 0 at σ = 8nτ formed as the cap forms it, also on series in (n, σ, τ).
@testitem "M06 F and D" setup = [M06KernelParams] begin
    using .M06KernelParams: CD, rel
    using PureXC.PureTaylor: variable
    @test rel(PureXC._m06_F(1.0e-10, CD, 200.0), 0.9816843611112658) && rel(PureXC._m06_F(5.0e-11, CD, 200.0), 0.6321205588285577)
    # The cut is strict: q == X is kept. Far below the cut F = q to rounding, which 1 − exp(−q) loses.
    @test rel(PureXC._m06_F(1.0, 1.0, 4.0), 0.9816843611112658)
    @test rel(PureXC._m06_F(1.0e-20, CD, 200.0), 4.0e-20)
    for T in (Float64, Float32), K in 0:4
        X = PureXC._scan_cutoff(T)
        cd = T(CD)
        # q = (2t̃/c_D)² against X in T, at the t̃ that rounds to the cut and its neighbours.
        q(t) = (2 * t / cd)^2
        t0 = cd * sqrt(X) / 2
        above = first(t for t in (t0, nextfloat(t0), nextfloat(t0, 2), nextfloat(t0, 3)) if q(t) > X)
        below = first(t for t in (t0, prevfloat(t0), prevfloat(t0, 2), prevfloat(t0, 3)) if q(t) <= X)
        Fa = PureXC._m06_F(variable(Val(1), Val(K), Val(1), above), cd, X)
        Fb = PureXC._m06_F(variable(Val(1), Val(K), Val(1), below), cd, X)
        @test Fa.c[1] == 1 && all(iszero, Fa.c[2:end])
        @test K == 0 || !iszero(Fb.c[2])
        @test all(isfinite, Fb.c)
    end
    for T in (Float64, Float32), (n, τ) in ((0.3, 0.7), (1.0e-3, 1.0e-20), (100.0, 7000.0))
        n, τ = T(n), T(τ)
        σ = PureXC._mgga_cap(T(1.0e30), n, τ)
        @test PureXC._m06_D(n, σ, τ) == 0
        ns, σs, τs = (variable(Val(3), Val(2), Val(i), x) for (i, x) in ((1, n), (2, σ), (3, τ)))
        @test PureXC._m06_D(ns, σs, τs).c[1] == 0
    end
end

# Every kernel at the instantiations its `@strict_function` declaration lists (plain and series of
# orders 1 to 4 over one channel's variables, Float64 and Float32).
@testitem "M06 kernels are type stable, unboxed and allocation-free" tags = [:checks] begin
    using StrictModeTest
    P = PureXC
    d = P._M06_SIGNATURES
    fns = (t = P._m06_t, w = P._m06_w, z = P._m06_z, poly = P._m06_poly, h = P._vs98_h, g = P._b97_g, yg = P._b97_yg, D = P._m06_D, F = P._m06_F)
    sigs = vcat([(fns[k], s) for k in keys(fns) for s in d[k]], [(P._m06_constants, (Type{T},)) for T in (Float64, Float32)])
    @test length(sigs) == 10 * 10 + 2
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc))
    @test length(fs) == 3 * length(sigs) && StrictModeTest.StrictMode.nfailures(fs) == 0
end
