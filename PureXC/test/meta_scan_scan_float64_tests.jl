@testitem "meta-GGA signatures pass the StrictMode scan (scan_x, scan_c, orders 0 to 4, Float64)" tags = [:checks] setup = [MetaScan] begin
    @test isempty(MetaScan.failures((:scan_x, :scan_c), Float64, 0:4))
end
