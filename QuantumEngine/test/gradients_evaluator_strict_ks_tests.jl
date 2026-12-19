# The StrictMode proofs of the evaluator, the gradient workspace and the gradient on Kohn-Sham methods
# (`EvalStrict` is in `gradients_evaluator_strict_tests.jl`).

@testitem "evaluator: strict Kohn-Sham" tags = [:checks] setup = [Fixtures, TwoElectron, EvalStrict] begin
    using QuantumEngine.SCF: KohnSham, PackedJK, RIJK, RestrictedReference, UnrestrictedReference
    using QuantumEngine.DFT: resolve_functional
    water, oh = Fixtures.water(), Fixtures.oh_radical()
    pbe(T) = resolve_functional(Val(:pbe0), T)
    for (m, mol, ref, T) in (
            (KohnSham(pbe(Float64), PackedJK()), water, RestrictedReference(), Float64),
            (KohnSham(pbe(Float64), PackedJK()), oh, UnrestrictedReference(), Float64),
            (KohnSham(pbe(Float64), RIJK(TwoElectron.aux_for(water))), water, RestrictedReference(), Float64),
            (KohnSham(pbe(Float32), PackedJK()), water, RestrictedReference(), Float32),
        )
        @test EvalStrict.prove(EvalStrict.case_signatures(m, mol, ref, T))
    end
end
