# The local parts of PBE-vdW and B88-vdW: exchange plus PW92 LDA correlation, weights 1.
@testitem "pbe_vdw and b88_vdw equal the sum of their terms" begin
    flat(v) = v isa Tuple ? v : (v,)
    points = (
        (1.0e-6, 1.0e-14), (0.01, 0.001), (1.0, 0.5), (100.0, 1.0e4),
        ((0.3, 0.1), (0.02, 0.005, 0.01)), ((1.0, 0.001), (0.5, 1.0e-4, 1.0e-6)),
    )
    @test pbe_vdw() === XC(((1, pbe_x()), (1, lda_c_pw())); nlc = vdw_df1())
    @test b88_vdw() === XC(((1, b88_x()), (1, lda_c_pw())); nlc = vdw_df1())
    @test family(pbe_vdw()) === :gga && family(b88_vdw()) === :gga
    @test iszero(exx_fraction(pbe_vdw())) && iszero(exx_fraction(b88_vdw()))
    for (build, xterm) in ((pbe_vdw, pbe_x), (b88_vdw, b88_x)), T in (Float64, Float32), K in 0:4, x in points
        f = build(T)
        S = PureXC._evaluation_type(f, T, Val(K))
        xt = map(a -> a isa Tuple ? T.(a) : T(a), x)
        xs = map(a -> a isa Tuple ? S.(a) : S(a), xt)
        PureXC._inputs_ok(f, Val(K), xt...) || continue
        out = xc_derivatives(f, Val(K), xt...)
        rx = xc_derivatives(PureXC._functional_in(xterm(T), T, S), Val(K), xs...)
        rc = xc_derivatives(PureXC._functional_in(lda_c_pw(T), T, S), Val(K), xs[1])
        keys(out) == keys(rx) || error("keys differ")
        for n in keys(out), (g, a, b) in zip(flat(out[n]), flat(rx[n]), haskey(rc, n) ? flat(rc[n]) : map(_ -> zero(S), flat(rx[n])))
            want, scale = big(a) + big(b), abs(big(a)) + abs(big(b))
            over = abs(want) > floatmax(T)
            good = over ? isinf(g) && sign(g) == sign(want) : max(abs(big(g) - want) - floatmin(T), 0) <= eps(T) * scale
            @test good
        end
    end
end
