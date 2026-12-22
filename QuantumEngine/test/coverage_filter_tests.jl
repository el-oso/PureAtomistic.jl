# The rule of `coverage/constant_methods.jl` that leaves one-line constant methods out of the coverable lines
# of the per-file coverage gate.

@testitem "coverage filter: the summary drops only the constant methods" begin
    include(joinpath(@__DIR__, "coverage", "constant_methods.jl"))
    C = ConstantMethods
    source = """
    f(::Int) = 1
    function g(x)
        y = 1
        return y + x
    end
    h(x) = g(x)
    k(::Real) = true
    """
    # Lines 1 and 7 record no count (-1 marks a line that is not coverable); lines 3 and 4 run, line 6 does not.
    @test C.summary(source, [0, -1, 2, 2, -1, 0, 0]) == (2, 3)
    # A constant method that ran is also left out.
    @test C.summary(source, [4, -1, 2, 2, -1, 0, 0]) == (2, 3)
    @test C.summary("f(x) = 1\n", [0]) == (0, 0)
    @test C.is_constant_method("f(::Val{3}) = nothing")
    @test !C.is_constant_method("f(x) = g(1)")
end
