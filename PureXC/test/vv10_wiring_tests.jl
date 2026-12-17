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

# The term constructors and the wiring of a nonlocal term into functionals, at Float32 and Float64.
@testitem "nonlocal terms and their wiring: StrictMode signatures" tags = [:checks] begin
    using StrictModeTest
    sigs = Tuple[]
    xc_types(T) = (typeof(pbe_vdw(T)), typeof(XC(((1, pbe_x(T)),); nlc = vv10(T))), typeof(XC(((1, pbe_x(T)),))), typeof(XC(((1, wb97m_v(T)),))))
    for T in (Float32, Float64)
        VV, VD = PureXC.VV10Correlation{T}, PureXC.VdWDFCorrelation{T}
        append!(
            sigs, Tuple[
                (VV, (T, T, T)), (VV, (T, T)), (PureXC.VV10Correlation, (T, T, T)), (VD, (T,)),
                (vv10, (Type{T},)), (vdw_df1, (Type{T},)),
                (PureXC._vv10_constants, (Type{T}, T)), (PureXC._vv10_round, (Type{T}, Float64, Float64, Int)),
                (nlc_workspace, (VV, Int)), (nlc_workspace, (VD, Int)),
                (nlc_parameters, (VV,)), (nlc_parameters, (typeof(pbe(T)),)), (nlc_parameters, (typeof(wb97m_v(T)),)),
                (nonlocal_term, (typeof(pbe(T)),)), (nonlocal_term, (typeof(wb97m_v(T)),)),
                (PureXC._nlc_in_number_type, (Nothing, Type{T})),
                (pbe_vdw, (Type{T},)), (b88_vdw, (Type{T},)),
            ]
        )
        for S in (Float32, Float64)
            push!(sigs, (PureXC._with_number_type, (VV, Type{S})), (PureXC._with_number_type, (VD, Type{S})))
            push!(sigs, (PureXC._nlc_in_number_type, (VV, Type{S})), (PureXC._nlc_in_number_type, (VD, Type{S})))
        end
        for X in xc_types(T)
            push!(sigs, (nonlocal_term, (X,)), (PureXC._terms_nonlocal, (fieldtype(X, :terms),)))
            push!(sigs, (PureXC._with_number_type, (X, Type{Float32})), (PureXC._with_number_type, (X, Type{Float64})), (PureXC._widened, (X, Type{Float64})))
            T === Float32 && push!(sigs, (PureXC._functional_in, (X, Type{Float32}, Type{Float64})))
            # The inner constructor that the keyword constructor ends in, with and without a term.
            push!(sigs, (X, (fieldtype(X, :terms), fieldtype(X, :exx), fieldtype(X, :pt2), fieldtype(X, :nlc))))
        end
    end
    push!(sigs, (vv10, ()), (vdw_df1, ()), (PureXC._terms_nonlocal, (Tuple{},)))
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
