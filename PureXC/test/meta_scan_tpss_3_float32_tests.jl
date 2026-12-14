@testitem "meta-GGA signatures pass the StrictMode scan (tpss, order 3, Float32)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:tpss,), Float32, 3:3))
end
