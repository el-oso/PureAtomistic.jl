@testitem "meta-GGA signatures pass the StrictMode scan (tpss, orders 0 to 2, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss,), Float64, 0:2))
end
