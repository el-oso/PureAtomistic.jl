# Share 9 of 10 of the allocation check of every bench cell: the functionals `FUNCTIONALS[9:10:end]`.
@testitem "every bench cell allocates nothing, share 9 of 10" tags = [:checks] setup = [CodeShape] begin
    using .CodeShape
    Base.include(Main, CodeShape.GRID)
    allocating, seen = CodeShape.allocation_part(9, 10)
    @test length(seen) == length(CodeShape.SPINS) * length(CodeShape.ORDERS) * length(CodeShape.PRECISIONS) * length(9:10:length(CodeShape.FUNCTIONALS))
    @test isempty(allocating)
    isempty(allocating) || println("cells whose xc_evaluate! allocates:\n  ", join(allocating, "\n  "))
end
