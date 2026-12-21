# The input-file text builder of the evaluator tests and the StrictMode proof of the one thing the whole-package
# sweep of `test/strict/check.jl` cannot judge in the evaluator: the constructor of the gradient workspace.

@testmodule EvalStrict begin
    export input_text

    "An input file of a method on the molecule `mol` (`:water` or `:oh`) with the extra lines `extra`."
    function input_text(mol::Symbol, method, extra = "")
        geometry = mol === :water ? "O 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n" : "O 0.0 0.0 0.0\nH 0.0 0.0 0.96966\n"
        mult = mol === :water ? 1 : 2
        return "charge 0\nmultiplicity $mult\n\ngeometry angstrom\n$geometry" * "end\n\nbasis sto-3g\nmethod $method\nscf_convergence 1e-8\nmax_iterations 200\n$extra"
    end
end

# Type constructors are not swept. The workspace is built from a state that has not run, which has the builder's type.
@testitem "evaluator: strict gradient workspace" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.SCF: SCFState, SCFOptions, RestrictedReference, HartreeFock, KohnSham, KohnShamWord, DirectJK, PackedJK
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: GradientWorkspace
    using StrictModeTest: test_signatures
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    sigs = Any[]
    for m in (HartreeFock(DirectJK()), KohnSham(resolve_functional(Val(:pbe0), Float64), PackedJK()), KohnShamWord(2, PackedJK()))
        st = SCFState(RestrictedReference(), water, bs, m; options = SCFOptions())
        push!(sigs, (GradientWorkspace, (typeof(water), typeof(bs), typeof(st.builder))))
        close(st)
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
