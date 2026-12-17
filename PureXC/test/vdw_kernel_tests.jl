# The vdW-DF kernel reference of `scans/vdw_kernel_reference.jl`.

@testmodule VdWReference begin
    include(joinpath(@__DIR__, "scans", "vdw_kernel_reference.jl"))
end

@testitem "vdW-DF reference kernel: value, symmetry, asymptote" setup = [VdWReference] begin
    V = VdWReference.VdWKernelReference
    cfg = V.default_config(Float64)
    @test V.kernel_phi(1.0, 1.0, cfg) ≈ 0.117473288971811 rtol = 1.0e-12
    @test V.kernel_phi(0.3, 2.0, cfg) ≈ V.kernel_phi(2.0, 0.3, cfg) rtol = 1.0e-12
    C = 12 * (4π / 9)^3
    for (d, dp) in ((30.0, 25.0), (40.0, 40.0))
        asym = -C / (d^2 * dp^2 * (d^2 + dp^2))
        @test V.kernel_phi(d, dp, cfg) ≈ asym rtol = 1.0e-2
    end
end

# [D04]: the integral of 4π D² φ(D, D) over all D vanishes. The terms below and beyond D = 40 are each
# about 1e-3 in magnitude.
@testitem "vdW-DF reference kernel: uniform-gas sum rule" setup = [VdWReference] begin
    V = VdWReference.VdWKernelReference
    below, tail, total = V.sum_rule()
    @test abs(below) > 1.0e-3 && abs(tail) > 1.0e-3
    @test abs(total) < 1.0e-9
end

@testitem "vdW-DF reference kernel: strict signatures" tags = [:checks] setup = [VdWReference] begin
    using StrictModeTest
    V = VdWReference.VdWKernelReference
    sigs = Tuple[]
    # BigFloat fails :noboxing even for `x -> x * x + 1` (heap-allocated number type), so only Float64 is proved.
    for T in (Float64,)
        push!(sigs, (V.kernel_phi, (T, T, V.Config)))
        push!(sigs, (V.nu_of, (T, T, T)))
        push!(sigs, (V.cos_minus_sinc, (T,)))
        push!(sigs, (V.gauss_legendre, (Type{T}, Int)))
        push!(sigs, (V.panel_nodes, (Vector{T}, V.Config)))
        push!(sigs, (V.graded_edges, (T, T, T, T, T)))
        push!(sigs, (V.pair_form, (NTuple{4, Complex{T}},)))
    end
    fs = test_signatures(sigs; guarantees = (:typestable, :noboxing))
    @test iszero(StrictModeTest.StrictMode.nfailures(fs))
end
