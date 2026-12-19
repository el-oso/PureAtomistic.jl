# Allocation, type-stability and boxing proofs of `m06l_x`, the point evaluations and the array layer
# (the array fixtures are those of m06_tests.jl and mgga_tests.jl).

@testitem "m06l_x and m062x_x allocate nothing" tags = [:checks] begin
    using StrictModeTest, PureTaylor
    for T in (Float32, Float64), build in (m06l_x, m062x_x)
        f = build(T)
        x = (T(0.3), T(0.02), T(0.1))
        xp = ((T(0.3), T(0.1)), (T(0.02), T(0.005), T(0.01)), (T(0.1), T(0.05)))
        for a in (map(v -> fill(v, 4), x), map(v -> repeat(collect(v), 1, 4), xp))
            out = xc_outputs(f, Val(2), a...)
            xc_evaluate!(out, f, Val(2), a...)
            @test (@test_noalloc xc_evaluate!(out, f, Val(2), a[1], a[2], a[3])) isa NamedTuple
        end
    end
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
