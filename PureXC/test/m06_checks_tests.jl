# Allocation, type-stability and boxing proofs of `m06l_x`, the point evaluations and the array layer
# (the array fixtures are those of m06_tests.jl and mgga_tests.jl).

@testitem "m06l_x and m062x_x allocate nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64), build in (m06l_x, m062x_x)
        f = build(T)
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
    g0 = m062x_x()
    a3 = variable(Val(1), Val(1), Val(1), g0.a[4])
    g = PureXC.M06Exchange{typeof(a3)}(Base.setindex(g0.a, a3, 4), g0.d, g0.αx, g0.κ, g0.μ, g0.exx, g0.thresholds, g0.tau_threshold)
    energy_density(g, 0.3, 0.02, 0.1)
    @test (@test_noalloc energy_density(g, 0.3, 0.02, 0.1)) isa Taylor
end

# StrictModeTest on every instantiation the `@strict_function` declarations of m06_x.jl list (plain
# and series of orders 1 to 4, Float64 and Float32, both spins), and on the point evaluations at
# orders 0 to 4.
@testitem "m06l_x and m062x_x functions are type stable and unboxed" tags = [:checks] begin
    using StrictModeTest
    P = PureXC
    d = P._M06_X_SIGNATURES
    fns = (
        term = P._m06_x_term, fx = P._m06_pbe_fx, channel = P._m06_x_channel, energy = P._energy_density,
        h = P._m06_h, tail = P._m06_x_tail, name = P._m06_x_name, default = P._m06_x_default, seeds = P._m06_x_seeds, scales = P._seed_scales, polarized = P._m06_x_polarized,
        at = P._derivatives_at, cutoff = P._cutoff, s2 = P._m06_x_s2, check_s2 = P._check_m06_x_s2,
        s2_max = P._m06_x_s2_max, domain = P._check_mgga_domain, domain_ok = P._mgga_domain_ok,
    )
    @test Set(keys(fns)) == Set(keys(d))
    sigs = Any[(fns[k], s) for k in keys(fns) for s in d[k]]
    for T in (Float64, Float32)
        for F in (typeof(m06l_x(T)), typeof(m062x_x(T)))
            push!(sigs, (P._float32_max_order, (Type{F},)))
            for K in 0:4
                push!(sigs, (xc_derivatives, (F, Val{K}, T, T, T)))
                push!(sigs, (xc_derivatives, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
            end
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
