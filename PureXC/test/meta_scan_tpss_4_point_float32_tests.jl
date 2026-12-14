@testitem "meta-GGA signatures pass the StrictMode scan (tpss, order 4, point signatures, Float32)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss,), Float32, 4:4, kinds = (:point,)))
end
