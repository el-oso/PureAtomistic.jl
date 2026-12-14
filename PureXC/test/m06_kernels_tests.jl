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
