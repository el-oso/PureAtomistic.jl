@testitem "meta-GGA signatures pass the StrictMode scan (tpss_x, tpss_c, orders 0 to 2, Float32)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss_x,), Float32, 0:4))
    @test isempty(MetaScan.failures((:tpss_c,), Float32, 0:2))
end
