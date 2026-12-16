@testmodule IncompleteFunctionals begin
    using PureXC

    # No method of the functional contract is defined for these types.
    struct NoMethodsLDA <: PureXC.AbstractLDA{Float64} end
    struct NoMethodsGGA <: PureXC.AbstractGGA{Float64} end
    struct NoMethodsMGGA <: PureXC.AbstractMGGA{Float64} end

    # Every method of the contracts but `kind`.
    struct NoKind <: PureXC.AbstractLDA{Float64} end
    PureXC._with_number_type(f::NoKind, ::Type) = f
    PureXC._energy_density(::NoKind, ρ) = ρ
    PureXC._cutoff(::NoKind, ρ) = false

    # Every method of the contracts but `_cutoff`.
    struct NoCutoffLDA <: PureXC.AbstractLDA{Float64} end
    PureXC.kind(::NoCutoffLDA) = :exchange
    PureXC._with_number_type(f::NoCutoffLDA, ::Type) = f
    PureXC._energy_density(::NoCutoffLDA, ρ) = ρ
    struct NoCutoffGGA <: PureXC.AbstractGGA{Float64} end
    PureXC.kind(::NoCutoffGGA) = :exchange
    PureXC._with_number_type(f::NoCutoffGGA, ::Type) = f
    PureXC._energy_density(::NoCutoffGGA, ρ, σ) = ρ * σ
    struct NoCutoffMGGA <: PureXC.AbstractMGGA{Float64} end
    PureXC.kind(::NoCutoffMGGA) = :exchange
    PureXC._with_number_type(f::NoCutoffMGGA, ::Type) = f
    PureXC._energy_density(::NoCutoffMGGA, ρ, σ, τ) = ρ * σ * τ
end

@testitem "shipped functionals satisfy their contracts" begin
    using TypeContracts
    for T in (Float64, Float32)
        for f in (
                lda_x(T), lda_c_pw(T), lda_c_pw_mod(T), lda_c_vwn(T), lda_c_vwn_rpa(T), lda_c_pz(T), pbe_x(T), pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), pbe(T), b3lyp(T), b2plyp(T), dsd_pbep86(T), mpw2plyp(T),
                tpss_x(T), tpss_c(T), tpss(T), scan_x(T), scan_c(T), scan(T), m06l_x(T), m06l_c(T), m06l(T), m062x_x(T), m062x_c(T), m062x(T), wb97x_d(T), wb97m_v(T), pbe_vdw(T), b88_vdw(T),
            )
            F = typeof(f)
            @test isconcretetype(F)
            @test check_contract(F).passed
            @test implements(F, AbstractFunctional)
        end
        for f in (lda_x(T), lda_c_vwn(T), lda_c_vwn_rpa(T), lda_c_pz(T))
            @test implements(typeof(f), AbstractLDA)
        end
        @test implements(typeof(tpss_x(T)), AbstractMGGA)
        @test implements(typeof(scan_x(T)), AbstractMGGA)
        @test implements(typeof(m06l_x(T)), AbstractMGGA)
        @test implements(typeof(m062x_x(T)), AbstractMGGA)
        @test implements(typeof(wb97m_v(T)), AbstractMGGA)
        for f in (pbe_c(T), b88_x(T), lyp_c(T), p86_c(T), mpw91_x(T), wb97x_d(T))
            @test implements(typeof(f), AbstractGGA)
        end
        @test implements(typeof(tpss_c(T)), AbstractMGGA)
        @test implements(typeof(scan_c(T)), AbstractMGGA)
        @test implements(typeof(m06l_c(T)), AbstractMGGA)
        @test implements(typeof(m062x_c(T)), AbstractMGGA)
    end
end

@testitem "an incomplete functional fails its contract" setup = [IncompleteFunctionals] begin
    using TypeContracts
    using .IncompleteFunctionals: NoMethodsLDA, NoMethodsGGA, NoMethodsMGGA, NoKind, NoCutoffLDA, NoCutoffGGA, NoCutoffMGGA
    for F in (NoMethodsLDA, NoMethodsGGA, NoMethodsMGGA, NoKind)
        @test_throws "does not satisfy interface contract" check_contract(F)
        @test !implements(F, AbstractFunctional)
    end
    @test_throws "kind(::Self) :: Symbol" check_contract(NoKind)
    @test !implements(NoMethodsLDA, AbstractLDA)
    @test !implements(NoMethodsGGA, AbstractGGA)
    @test !implements(NoMethodsMGGA, AbstractMGGA)
    for F in (NoCutoffLDA, NoCutoffGGA, NoCutoffMGGA)
        @test_throws "does not satisfy interface contract" check_contract(F)
        @test implements(F, AbstractFunctional)
    end
    @test !implements(NoCutoffLDA, AbstractLDA)
    @test !implements(NoCutoffGGA, AbstractGGA)
    @test !implements(NoCutoffMGGA, AbstractMGGA)
    @test_throws "_cutoff(::Self, ::Real)" check_contract(NoCutoffLDA)
    @test_throws "_cutoff(::Self, ::Real, ::Real)" check_contract(NoCutoffGGA)
    @test_throws "_cutoff(::Self, ::Real, ::Real, ::Real)" check_contract(NoCutoffMGGA)
end

@testitem "contract specs allocate nothing" tags = [:checks] begin
    using TypeContracts
    using StrictModeTest
    for T in (AbstractFunctional, AbstractLDA, AbstractGGA, AbstractMGGA)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc TypeContracts._contract_specs(T)) isa TypeContracts._SpecList
    end
end
