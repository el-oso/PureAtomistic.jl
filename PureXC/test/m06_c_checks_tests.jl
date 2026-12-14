# Allocation, type-stability and boxing proofs of the point evaluations of `m06l_c` and of every
# compiled specialization of m06_c.jl.

@testitem "m06l_c allocates nothing and is type stable" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32), build in (m06l_c, m062x_c), K in (1, 2)
        f = build(T)
        ρ, σ, τ = (T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), T(0.15))
        xc_derivatives(f, Val(K), ρ, σ, τ)
        @test (@test_noalloc xc_derivatives(f, Val(K), ρ, σ, τ)) isa NamedTuple
        xc_derivatives(f, Val(K), T(0.3), T(0.02), T(0.5))
        @test (@test_noalloc xc_derivatives(f, Val(K), T(0.3), T(0.02), T(0.5))) isa NamedTuple
    end
    # Every Float64 and Float32 specialization of the functions of m06_c.jl that the evaluations at
    # orders 0 to 2 compile, both spin cases, both polarized forms of e_αβ^UEG, and the declared
    # instantiations of its kernels at orders 0 to 4 (`_M06_C_SIGNATURES`).
    for T in (Float64, Float32), K in 0:2
        g = m06l_c(T)
        xp = ((T(0.2), T(0.1)), (T(0.01), T(0.002), T(0.005)), (T(0.25), T(0.15)))
        xc_derivatives(g, Val(K), xp...)
        xc_derivatives(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._derivatives_at(g, Val(K), xp...)
        PureXC._derivatives_at(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._derivatives_default(g, Val(K), xp...)
        PureXC._check_mgga_domain(g, Val(K), xp...)
        PureXC._check_mgga_domain(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._m06_c_s2_max(T, Val(K))
        PureXC._mgga_domain_ok(g, Val(K), xp...)
        PureXC._mgga_domain_ok(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._may_raise(g, T, Val(K))
        PureXC._seeds_raised(g, Val(K), xp...)
        PureXC._seeds_raised(g, Val(K), T(0.3), T(0.02), T(0.5))
        PureXC._with_number_type(g, Float64)
        PureXC._widened(g, Float64)
        kind(g)
    end
    file = pkgdir(PureXC, "src", "mgga", "m06_c.jl")
    functions = (
        m06l_c, m062x_c, PureXC.kind, PureXC._with_number_type, PureXC._widened, PureXC._m06l_c_params, PureXC._m062x_c_params,
        PureXC._m06_c_parameters, PureXC._check_m06_c_parameters, PureXC._m06_c_xt, PureXC._m06_c_same,
        PureXC._m06_c_opposite, PureXC._energy_density, PureXC._cutoff, PureXC._m06_c_seeds,
        PureXC._seed_scales, PureXC._m06_c_same_channel, PureXC._m06_c_ueg, PureXC._m06_c_combine,
        PureXC._m06_c_scaled, PureXC._m06_c_a3, PureXC._m06_c_polarized, PureXC._derivatives_at,
        PureXC._derivatives_default, PureXC._may_raise, PureXC._seeds_raised, PureXC._float32_max_order,
        PureXC._m06_c_s2_max, PureXC._m06_c_s2, PureXC._check_mgga_domain, PureXC._mgga_domain_ok, PureXC._check_m06_c_s2,
    )
    sigs = Any[]
    for g in functions, m in methods(g)
        string(m.file) == file || continue
        for mi in Base.specializations(m)
            Base.isdispatchtuple(mi.specTypes) || continue
            ps = Tuple(mi.specTypes.parameters[2:end])
            occursin("BigFloat", string(ps)) && continue
            push!(sigs, (g, ps))
        end
    end
    d = PureXC._M06_C_SIGNATURES
    for (k, g) in pairs((xt = PureXC._m06_c_xt, same = PureXC._m06_c_same, opposite = PureXC._m06_c_opposite, ueg = PureXC._m06_c_ueg, a3 = PureXC._m06_c_a3)), s in d[k]
        push!(sigs, (g, Tuple(s)))
    end
    unique!(sigs)
    @test all(g -> any(s -> s[1] === g, sigs), functions)
    @test count(s -> s[1] === PureXC._m06_c_polarized, sigs) >= 12
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
    # Release the compiled code the proofs retain before the scan reads the same signatures again.
    fs = nothing
    StrictModeTest.StrictMode.clear_cache!()
    GC.gc()
    # The value-free scan that `@strict_policy` applies, on the same signatures: it also rejects a
    # non-concrete value that the optimizer leaves in the code, where the proofs above see no call.
    scan = reduce(vcat, [StrictModeTest.StrictMode.findings(g, s; guarantees = (:typestable, :noboxing)) for (g, s) in sigs])
    @test iszero(StrictModeTest.StrictMode.nfailures(scan))
    iszero(StrictModeTest.StrictMode.nfailures(scan)) ||
        println(StrictModeTest.StrictMode.format_findings(filter(f -> f.status === :fail, scan); format = :text))
end
