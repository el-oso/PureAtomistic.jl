@testitem "meta-GGA signatures pass the StrictMode scan (tpss_c, order 4, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss_c,), Float64, 4:4))
end
