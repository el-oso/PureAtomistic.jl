@testitem "meta-GGA signatures pass the StrictMode scan (tpss, order 4, point signatures, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss,), Float64, 4:4, kinds = (:point,)))
end
