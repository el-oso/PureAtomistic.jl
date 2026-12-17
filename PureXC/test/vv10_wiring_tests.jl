# The nonlocal term as a property of a functional.

@testitem "VV10 parameters and nonlocal terms of the functionals" begin
    @test nlc_parameters(wb97m_v()) == (6.0, 0.01)
    @test nlc_parameters(pbe()) == (0.0, 0.0)
    @test nlc_parameters(vv10()) == (5.9, 0.0093)
    t = nonlocal_term(wb97m_v())
    @test t isa PureXC.VV10Correlation{Float64}
    @test nlc_parameters(t) == (6.0, 0.01) && t.density == 1.0e-13
    @test nonlocal_term(wb97m_v(Float32)) isa PureXC.VV10Correlation{Float32}
    @test isnothing(nonlocal_term(pbe())) && isnothing(nonlocal_term(lda_x()))
    # An XC carries a term of its own, or the one of a member.
    own = vv10(b = 6.0, C = 0.01)
    @test nonlocal_term(XC(((1, pbe_x()),); nlc = own)) === own
    @test nonlocal_term(XC(((1, wb97m_v()),))) isa PureXC.VV10Correlation
    @test isnothing(nonlocal_term(XC(((1, pbe_x()),))))
    @test_throws "nlc must be a NonlocalCorrelation or nothing" XC(((1, pbe_x()),); nlc = 3)
    @test nonlocal_term(PureXC._widened(XC(((1, pbe_x()),); nlc = own), BigFloat)) === own
    # The Float32 evaluation functional holds the local terms of the widened XC and no nonlocal term.
    own32 = vv10(Float32)
    x32 = XC(((1, pbe_x(Float32)), (1, lda_c_pw(Float32))); nlc = own32)
    ev = PureXC._functional_in(x32, Float32, Float64)
    @test isnothing(ev.nlc) && ev.terms == PureXC._widened(x32, Float64).terms
    @test nonlocal_term(x32) === own32
end

@testitem "xc_evaluate! ignores the nonlocal term, bit for bit" begin
    ρ = [0.01, 0.2, 1.3, 0.05]
    σ = [1.0e-4, 0.3, 0.9, 2.0e-3]
    own = vv10()
    for (plain, with) in ((XC(((1, pbe_x()), (1, pbe_c()))), XC(((1, pbe_x()), (1, pbe_c())); nlc = own)), (pbe(), pbe()))
        for k in (Val(0), Val(1))
            a = xc_evaluate!(xc_outputs(plain, k, ρ, σ), plain, k, ρ, σ)
            b = xc_evaluate!(xc_outputs(with, k, ρ, σ), with, k, ρ, σ)
            @test a == b
        end
    end
end

@testitem "VV10 term built without a density threshold" begin
    t = PureXC.VV10Correlation{Float64}(6, 0.01)
    @test nlc_parameters(t) == (6.0, 0.01) && t.density == 1.0e-15
end

@testitem "the number type of a functional converts its nonlocal term" begin
    for (term, kind) in ((vv10(b = 6.0, C = 0.01, density_threshold = 1.0e-13), PureXC.VV10Correlation), (vdw_df1(density_threshold = 1.0e-13), PureXC.VdWDFCorrelation))
        xc = XC(((1, pbe_x(Float32)),); nlc = term)
        f32 = PureXC._with_number_type(xc, Float32)
        @test nonlocal_term(f32) isa kind{Float32}
        @test nonlocal_term(f32).density === 1.0f-13
        @test nonlocal_term(PureXC._with_number_type(f32, Float64)) isa kind{Float64}
        @test nonlocal_term(PureXC._with_number_type(xc, BigFloat)) isa kind{BigFloat}
    end
    @test nlc_parameters(nonlocal_term(PureXC._with_number_type(XC(((1, pbe_x(Float32)),); nlc = vv10(b = 6.0, C = 0.01)), Float32))) === (6.0f0, 0.01f0)
    @test isnothing(nonlocal_term(PureXC._with_number_type(XC(((1, pbe_x(Float32)),)), Float32)))
    # A member's term follows the member.
    @test nonlocal_term(PureXC._with_number_type(wb97m_v(Float32), Float64)) isa PureXC.VV10Correlation{Float64}
    @test nonlocal_term(PureXC._with_number_type(pbe_vdw(Float32), Float64)) isa PureXC.VdWDFCorrelation{Float64}
end
