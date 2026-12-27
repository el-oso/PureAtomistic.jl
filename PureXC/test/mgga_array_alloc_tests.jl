# The meta-GGA array layer allocates nothing (fixtures of mgga_tests.jl). The dense call of every functional of the bench is proved by its
# bench cell (codeshape_alloc_*_tests.jl); here the view, OffsetArray and reshaped arrays that take the checked loop, for one toy and the
# shipped meta-GGAs that test their seeds or differ in the loop: dense or strided-view inputs into every kind of output but the dense one.
# The wrapper code does not depend on the functional, so every functional is checked with view arrays and tpss_x alone with OffsetArray and
# reshaped ones.
@testitem "meta-GGA array layer allocates nothing" tags = [:checks] setup = [MGGAFixtures, MGGAArrays] begin
    using StrictModeTest
    using OffsetArrays
    using .MGGAArrays: inputs, istoy
    using .MGGAFixtures: ToyTau
    # A function barrier, so that `@allocated` measures the call alone.
    allocated(out, f, k, x) = @allocated xc_evaluate!(out, f, k, x...)
    view_of(a) = view(a, axes(a)...)
    kinds = (
        (identity, view_of), (identity, a -> OffsetArray(a, 0, 0)), (identity, a -> reshape(view(vec(a), :), size(a))),
        (view_of, identity), (view_of, view_of), (view_of, a -> OffsetArray(a, 0, 0)), (view_of, a -> reshape(view(vec(a), :), size(a))),
    )
    for polarized in (false, true), f in (ToyTau(), tpss_x(), tpss_c(), m06l_c(), m06l_x(), scan_x()), (inwrap, outwrap) in (f isa PureXC.TPSSExchange ? kinds : kinds[[1, 4, 5]])
        x = map(inwrap, inputs(Float64, 50; polarized, thresholds = !istoy(f)))
        out = map(outwrap, xc_outputs(f, Val(2), x...))
        xc_evaluate!(out, f, Val(2), x...)
        @test allocated(out, f, Val(2), x) == 0
        # @test_noalloc throws a StrictViolation unless AllocCheck proves the call allocation-free.
        @test (@test_noalloc xc_evaluate!(out, f, Val(2), x[1], x[2], x[3])) === out
    end
end
