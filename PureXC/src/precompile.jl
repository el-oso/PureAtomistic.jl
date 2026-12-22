# Precompile workload: `xc_outputs` and `xc_evaluate!` to second order, restricted and polarized, in Float64, on arrays
# and on the views of their leading points that a loop over grid batches passes.
# The functionals are named here one by one, the distinct types of QuantumEngine's method words (`DFT.AVAILABLE`): each adds
# about 20 MB to the package image, so a functional added to PureXC is not compiled ahead unless it is added to this list.
using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    functionals = (
        XC(((1, lda_x()), (1, lda_c_vwn()))), pbe(), XC(((1, b88_x()), (1, lyp_c()))), b3lyp(), mpw2plyp(), dsd_pbep86(), tpss(),
    )
    ρ, σ, τ = [0.3, 0.2, 0.1], [0.1, 0.05, 0.02], [0.4, 0.3, 0.2]
    ρs, σs, τs = [0.15 0.1 0.05; 0.15 0.1 0.05], [0.02 0.01 0.005; 0.01 0.005 0.002; 0.02 0.01 0.005], [0.2 0.15 0.1; 0.2 0.15 0.1]
    @compile_workload begin
        for f in functionals
            n = family(f) === :lda ? 1 : family(f) === :gga ? 2 : 3
            for k in (Val(1), Val(2))
                x, xs = (ρ, σ, τ)[1:n], (ρs, σs, τs)[1:n]
                out, outs = xc_outputs(f, k, x...), xc_outputs(f, k, xs...)
                xc_evaluate!(NamedTuple{keys(out)}(view.(values(out), :, Ref(1:2))), f, k, view.(x, Ref(1:2))...)
                xc_evaluate!(NamedTuple{keys(outs)}(view.(values(outs), :, Ref(1:2))), f, k, view.(xs, :, Ref(1:2))...)
            end
        end
    end
end
