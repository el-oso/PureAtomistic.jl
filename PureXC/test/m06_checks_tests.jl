# Allocation, type-stability and boxing proofs of `m06l_x`, the point evaluations and the array layer
# (the array fixtures are those of m06_tests.jl and mgga_tests.jl).

@testitem "m06l_x allocates nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64)
        f = m06l_x(T)
        x = (T(0.3), T(0.02), T(0.1))
        xp = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.1), T(0.05)))
        for K in (1, 2)
            xc_derivatives(f, Val(K), x...)
            xc_derivatives(f, Val(K), xp...)
            @test (@test_noalloc xc_derivatives(f, Val(K), x[1], x[2], x[3])) isa NamedTuple
            @test (@test_noalloc xc_derivatives(f, Val(K), xp[1], xp[2], xp[3])) isa NamedTuple
        end
        for a in (map(v -> fill(v, 4), x), map(v -> repeat(collect(v), 1, 4), xp))
            out = xc_outputs(f, Val(2), a...)
            xc_evaluate!(out, f, Val(2), a...)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), a[1], a[2], a[3])) isa NamedTuple
        end
    end
    f0 = m06l_x()
    k = variable(Val(1), Val(1), Val(1), f0.d[2])
    f = PureXC.M06Exchange{typeof(k)}(f0.a, Base.setindex(f0.d, k, 2), f0.αx, f0.κ, f0.μ, f0.exx, f0.thresholds, f0.tau_threshold)
    energy_density(f, 0.3, 0.02, 0.1)
    @test (@test_noalloc energy_density(f, 0.3, 0.02, 0.1)) isa Taylor
end

# StrictModeTest on every instantiation the `@strict_function` declarations of m06_x.jl list (plain
# and series of orders 1 to 4, Float64 and Float32, both spins), and on the point evaluations at
# orders 0 to 4.
@testitem "m06l_x functions are type stable and unboxed" tags = [:checks] begin
    using StrictModeTest
    P = PureXC
    d = P._M06_X_SIGNATURES
    fns = (
        term = P._m06_x_term, fx = P._m06_pbe_fx, channel = P._m06_x_channel, energy = P._energy_density,
        h = P._m06_h, seeds = P._m06_x_seeds, scales = P._seed_scales, polarized = P._m06_x_polarized,
        at = P._derivatives_at, cutoff = P._cutoff, s2 = P._m06_x_s2, check_s2 = P._check_m06_x_s2,
        s2_max = P._m06_x_s2_max, domain = P._check_mgga_domain, domain_ok = P._mgga_domain_ok,
    )
    @test Set(keys(fns)) == Set(keys(d))
    sigs = Any[(fns[k], s) for k in keys(fns) for s in d[k]]
    for T in (Float64, Float32)
        F = typeof(m06l_x(T))
        push!(sigs, (P._float32_max_order, (Type{F},)))
        for K in 0:4
            push!(sigs, (xc_derivatives, (F, Val{K}, T, T, T)))
            push!(sigs, (xc_derivatives, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
        end
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end

# No allocation with Array and view inputs, and into view, OffsetArray and reshape outputs.
@testitem "m06l_x array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays, M06Arrays] begin
    using StrictModeTest, OffsetArrays
    using .M06Arrays: functionals, inputs
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    for T in (Float64, Float32), polarized in (false, true), f in functionals(T), wrap in (identity, a -> view(a, axes(a)...))
        x = map(wrap, inputs(T, 50; polarized))
        for outwrap in (identity, a -> view(a, axes(a)...), a -> OffsetArray(a, 0, 0), a -> reshape(view(vec(a), :), size(a)))
            out = map(outwrap, xc_outputs(f, Val(2), x...))
            xc_evaluate!(out, f, Val(2), x...)
            @test iszero(allocated(out, f, Val(2), x))
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), x[1], x[2], x[3])) === out
        end
    end
end

@testitem "m06l_c allocates nothing and is type stable" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32), K in (1, 2)
        f = m06l_c(T)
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
        m06l_c, PureXC.kind, PureXC._with_number_type, PureXC._widened, PureXC._m06l_c_params,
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
    # The value-free scan that `@strict_policy` applies, on the same signatures: it also rejects a
    # non-concrete value that the optimizer leaves in the code, where the proofs above see no call.
    scan = reduce(vcat, [StrictModeTest.StrictMode.findings(g, s; guarantees = (:typestable, :noboxing)) for (g, s) in sigs])
    @test iszero(StrictModeTest.StrictMode.nfailures(scan))
    iszero(StrictModeTest.StrictMode.nfailures(scan)) ||
        println(StrictModeTest.StrictMode.format_findings(filter(f -> f.status === :fail, scan); format = :text))
end

# `xc_evaluate!` of m06l_c on dense and wrapped arrays of both number types and spin cases, at both
# orders the point layer is proved at.
@testitem "m06l_c xc_evaluate! allocates nothing" tags = [:checks] begin
    using StrictModeTest
    for T in (Float64, Float32), polarized in (false, true), K in (1, 2), wrap in (identity, a -> view(a, axes(a)...))
        f = m06l_c(T)
        ρ = polarized ? repeat(T[0.2, 0.1], 1, 8) : fill(T(0.3), 8)
        σ = polarized ? repeat(T[0.01, 0.002, 0.005], 1, 8) : fill(T(0.02), 8)
        τ = polarized ? repeat(T[0.25, 0.15], 1, 8) : fill(T(0.5), 8)
        out = map(wrap, xc_outputs(f, Val(K), ρ, σ, τ))
        xc_evaluate!(out, f, Val(K), ρ, σ, τ)
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(K), ρ, σ, τ)) === out
    end
end
