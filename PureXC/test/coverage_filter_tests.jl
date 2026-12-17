# The rule of `coverage/constant_methods.jl` that leaves one-line constant methods out of the coverable lines.

@testitem "coverage filter: one-line constant methods are not coverable" begin
    include(joinpath(@__DIR__, "coverage", "constant_methods.jl"))
    C = ConstantMethods
    constant = [
        "kind(::XC) = 1",
        "@inline _nlc_omit_diagonal(::VdWDFCorrelation) = true",
        "_nlc_nparams(::VdWDFCorrelation) = 1",
        "f(::Type{T}) where {T} = false",
        "f(::Val{3}) = nothing",
        "Base.f(::Real) = :symbol",
        "f(x::Float32) = 1.5f-3",
        "f(::T, y = 2) where T = -0x1F # a comment",
        "@inline _b88_large_y(::Type{Float64}, ::Val{1}) = 0x1p640",
        "@inline f(::Type{Float64}) where {T <: Real} = 2.5e10",
    ]
    for l in constant
        @test C.is_constant_method(l)
    end
    counted = [
        "f(x) = g(x)",
        "f(x) = x",
        "f(::T) = SOME_CONSTANT",
        "f(x) = 1 + x",
        "f(x) = g(1)",
        "f() = 1:3",
        "f(x) = (1, 2)",
        "f(x) = \"text\"",
        "f(x) =",
        "    f(x) = 1",
        "    return 1",
        "x = 1",
        "const X = 1",
        "function f(x)",
        "end",
        "",
    ]
    for l in counted
        @test !C.is_constant_method(l)
    end
end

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
    coverage = [0, -1, 2, 2, -1, 0, 0]
    @test C.summary(source, coverage) == (2, 3)
    # A constant method that ran is also left out.
    @test C.summary(source, [4, -1, 2, 2, -1, 0, 0]) == (2, 3)
    @test C.summary("f(x) = 1\n", [0]) == (0, 0)
    @test C.summary("", Int[]) == (0, 0)
    # A count past the last line is coverable and not constant.
    @test C.summary("a\n", [1, 0, 1, 1]) == (3, 4)
end

@testitem "coverage filter: strict signatures" tags = [:checks] begin
    include(joinpath(@__DIR__, "coverage", "constant_methods.jl"))
    C = ConstantMethods
    using StrictModeTest
    fs = test_signatures(
        [(C.is_constant_method, (String,)), (C.is_constant_method, (SubString{String},)), (C.summary, (String, Vector{Int}))]; guarantees = (:typestable, :noboxing),
    )
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
