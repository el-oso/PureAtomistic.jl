# The StrictMode proofs of `gradient_from_input`'s helper `_input_gradient` for a restricted and an
# unrestricted reference (`EvalStrict` is in `gradients_evaluator_strict_tests.jl`).

@testitem "evaluator: strict input gradient, restricted" tags = [:checks] setup = [EvalStrict] begin
    using QuantumEngine.SCF: RestrictedReference
    @test EvalStrict.prove(Any[EvalStrict.input_gradient_signature(:water, "hf", RestrictedReference())])
end

@testitem "evaluator: strict input gradient, unrestricted" tags = [:checks] setup = [EvalStrict] begin
    using QuantumEngine.SCF: UnrestrictedReference
    @test EvalStrict.prove(Any[EvalStrict.input_gradient_signature(:oh, "uhf", UnrestrictedReference())])
end
