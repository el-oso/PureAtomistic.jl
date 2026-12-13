# Allocation, type-stability and boxing proofs of `scan_x`, the point evaluations and the array
# layer (the array fixtures are those of scan_tests.jl and mgga_tests.jl).

@testitem "scan_x allocates nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64)
        f = scan_x(T)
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
    f0 = scan_x()
    k = variable(Val(1), Val(1), Val(1), f0.k1)
    f = PureXC.SCANExchange{typeof(k)}(f0.c1, f0.c2, f0.d, k, f0.thresholds, f0.tau_threshold)
    energy_density(f, 0.3, 0.02, 0.1)
    @test (@test_noalloc energy_density(f, 0.3, 0.02, 0.1)) isa Taylor
end

# StrictModeTest on the new functions' concrete signatures: the helpers of rules 7–9 with plain and
# series arguments, the term, channel and energy density, the seeds, and the point evaluations at
# orders 0 to 2.
@testitem "scan_x functions are type stable and unboxed" tags = [:checks] begin
    using StrictModeTest
    using PureXC.PureTaylor: variable
    sigs = Any[]
    for T in (Float64, Float32)
        f = scan_x(T)
        F = typeof(f)
        for S in (T, typeof(variable(Val(1), Val(2), Val(1), one(T))), typeof(variable(Val(3), Val(2), Val(1), one(T))))
            push!(sigs, (PureXC._scan_gx, (S, T, T)))
            push!(sigs, (PureXC._scan_b4_term, (S, T, T, T)))
            push!(sigs, (PureXC._scan_b3_term, (S, T, T, T)))
            push!(sigs, (PureXC._scan_x_term, (F, S, S, S, Val{true})))
            push!(sigs, (PureXC._scan_x_term, (F, S, S, S, Val{false})))
            push!(sigs, (PureXC._energy_density, (F, S, S, S)))
            push!(sigs, (PureXC._scan_x_channel, (F, S, S, S)))
        end
        push!(sigs, (PureXC._scan_x_b4, (T,)))
        push!(sigs, (PureXC._scan_x_seeds, (F, T, T, T, Val{true})))
        push!(sigs, (PureXC._scan_x_seeds, (F, T, T, T, Val{false})))
        push!(sigs, (PureXC._scan_x_s2, (F, T, T, T, T)))
        push!(sigs, (PureXC._check_scan_x_s2, (Symbol, T, T, Val{2})))
        for K in 0:2
            push!(sigs, (PureXC._scan_x_s2_max, (Type{T}, Val{K})))
            push!(sigs, (PureXC._check_mgga_domain, (F, Val{K}, T, T, T)))
            push!(sigs, (PureXC._check_mgga_domain, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
            push!(sigs, (PureXC._mgga_domain_ok, (F, Val{K}, T, T, T)))
            push!(sigs, (PureXC._mgga_domain_ok, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
            push!(sigs, (PureXC._seed_scales, (F, Val{K}, T, T, T)))
            push!(sigs, (PureXC._seed_scales, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
        end
        push!(sigs, (PureXC._float32_max_order, (Type{F},)))
        for K in 0:2
            push!(sigs, (xc_derivatives, (F, Val{K}, T, T, T)))
            push!(sigs, (xc_derivatives, (F, Val{K}, NTuple{2, T}, NTuple{3, T}, NTuple{2, T})))
        end
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test length(fs) == 2 * length(sigs) && iszero(StrictModeTest.StrictMode.nfailures(fs))
end


# No allocation with Array and view inputs, and into view, OffsetArray and reshape outputs.
@testitem "scan_x array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays, SCANArrays] begin
    using StrictModeTest, OffsetArrays
    using .SCANArrays: functionals, inputs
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
