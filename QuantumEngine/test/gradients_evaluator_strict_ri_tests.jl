# The StrictMode proofs of the evaluator on the density-fitted Hartree-Fock paths (`EvalStrict` is in
# `gradients_evaluator_strict_tests.jl`).

@testitem "evaluator: strict density fitting" tags = [:checks] setup = [Fixtures, TwoElectron, EvalStrict] begin
    using QuantumEngine.SCF: HartreeFock, RIJ, RIJK, RIK, RestrictedReference
    water = Fixtures.water()
    aux = TwoElectron.aux_for(water)
    for path in (RIJ(aux), RIJK(aux), RIK(aux))
        @test EvalStrict.prove(EvalStrict.case_signatures(HartreeFock(path), water, RestrictedReference(), Float64))
    end
end
