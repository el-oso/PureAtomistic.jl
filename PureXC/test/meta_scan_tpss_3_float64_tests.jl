@testitem "meta-GGA signatures pass the StrictMode scan (tpss, order 3, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss,), Float64, 3:3))
end
