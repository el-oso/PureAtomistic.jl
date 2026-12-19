# The StrictMode proofs of the evaluator's entry points and helpers on the Hartree-Fock paths.

@testitem "evaluator: strict signatures" tags = [:checks] setup = [Fixtures, TwoElectron, EvalRef] begin
    using QuantumEngine.SCF: SCFState, HartreeFock, DirectJK, RIJK, RestrictedReference
    using QuantumEngine.Gradients: Gradients, Evaluator, GradientWorkspace
    using StrictModeTest: test_signatures
    water = Fixtures.water()
    M = typeof(water)
    bs = build_basis(water, "6-31g")
    sigs = Any[(Gradients._write_forces, (String, M, Float64, Matrix{Float64})), (Gradients._put, (IOStream, Float64))]
    for m in (HartreeFock(DirectJK()), HartreeFock(RIJK(TwoElectron.aux_for(water))))
        ev = Evaluator(m, "6-31g"; scf_options = EvalRef.tight())
        ev(water)
        st = SCFState(RestrictedReference(), water, bs, m; options = EvalRef.tight())
        ws = GradientWorkspace(water, bs, st.builder)
        append!(
            sigs, Any[
                (ev, (M,)), (Gradients._same_atoms, (typeof(ev), M)), (Gradients._method_for, (typeof(m), M, String, Type{Float64})),
                (Gradients._path_label, (typeof(st.builder), typeof(ws))),
            ]
        )
        close(ws)
        close(st)
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
