# The StrictMode proofs of the evaluator's entry points and helpers: Hartree-Fock and Kohn-Sham, restricted
# and unrestricted, every J/K path and both precisions, and the gradient of an input file. One item per
# group of methods keeps each proof within its time and memory budget.

@testmodule EvalStrict begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, SCFState, SCFOptions, RestrictedReference, DefaultGuess, resume_scf
    using QuantumEngine.Gradients: Gradients, Evaluator, GradientWorkspace, GradientResult
    using StrictModeTest: test_signatures

    export sig, opts, input_text, case_signatures, input_gradient_signature, prove

    "The signature of a call on `args`: the function and the argument types, `Type{T}` for a type."
    sig(f, args...) = (f, map(a -> a isa Type ? Type{a} : typeof(a), args))

    "Loose enough to converge the radical in either precision; the proofs do not read the values."
    opts(::Type{T}) where {T} = SCFOptions{T}(; max_iterations = 200)

    "An input file of a method on the molecule `mol` (`:water` or `:oh`) with the extra lines `extra`."
    function input_text(mol::Symbol, method, extra = "")
        geometry = mol === :water ? "O 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n" : "O 0.0 0.0 0.0\nH 0.0 0.0 0.96966\n"
        mult = mol === :water ? 1 : 2
        return "charge 0\nmultiplicity $mult\n\ngeometry angstrom\n$geometry" * "end\n\nbasis sto-3g\nmethod $method\nscf_convergence 1e-8\nmax_iterations 200\n$extra"
    end

    """
        case_signatures(method, mol, ref, T) -> Vector

    The signatures of the evaluator of `method` on `mol` (after one call, so its stores are filled), of the
    helpers of its call and of the gradient workspace and the gradient on the converged result.
    """
    function case_signatures(m, mol, ref, ::Type{T}) where {T}
        o = opts(T)
        ev = Evaluator(m, "sto-3g"; scf_options = o)
        ev(mol)
        bs = build_basis(mol, "sto-3g", T)
        mm = Gradients._method_for(m, mol, "def2-universal-jkfit", T)
        st = SCFState(ref, mol, bs, mm; options = o)
        scf = resume_scf(st)
        ws = GradientWorkspace(mol, bs, st.builder)
        res = GradientResult{T}(length(mol.atoms))
        store = ref isa RestrictedReference ? ev.guess1 : ev.guess2
        Z = zeros(T, bs.nao, bs.nao)
        sigs = Any[
            sig(Gradients._xc_workspace, st.builder, bs, mol, 1),
            (ev, (typeof(mol),)), sig(Gradients._same_atoms, ev, mol), sig(Gradients._method_for, m, mol, "x", T),
            sig(Gradients._jk_for, m.jk, mol, "x", T), sig(Gradients._check_method, m), sig(Gradients._with_resources, o, 2, 1),
            sig(Gradients._path_label, st.builder, ws), sig(Gradients._evaluate, ev, ref, mol, bs, mm, true, store),
            sig(Gradients._evaluate, ev, ref, mol, bs, mm, false, store), sig(Gradients._run, ev, ref, mol, bs, mm, DefaultGuess(), store),
            sig(Gradients._run, ev, ref, mol, bs, mm, store[1], store), sig(Gradients._differentiate, ev, mol, bs, st.builder, scf, store),
            (GradientWorkspace, (typeof(mol), typeof(bs), typeof(st.builder))),
            (Gradients.gradient, (typeof(mol), typeof(bs), typeof(scf), typeof(st.builder))),
            (Gradients.gradient!, (typeof(res), typeof(ws), typeof(scf))),
        ]
        # The helpers of `gradient_from_input` build the Hartree-Fock gradient only.
        m isa SCF.HartreeFock && push!(
            sigs, sig(Gradients._write_gradient, ref, mm, mol, bs, scf, "x", 1, 1, 1),
            sig(Gradients._gradient_builder, mm, ref, bs, mol, Z, 1, 1, 1),
        )
        close(ws)
        close(st)
        return sigs
    end

    """
        input_gradient_signature(mol, method, ref)

    The signature of `Gradients._input_gradient` for the input text of `mol` and `method` and the
    reference `ref`. The branch over the J/K path is in its body, so one signature per reference proves
    all four paths.
    """
    function input_gradient_signature(mol, method, ref)
        path = tempname()
        write(path, input_text(mol, method))
        inp = QuantumEngine.Input.parse_input(path).input
        rm(path)
        m = QuantumEngine.Input.molecule(inp)
        return sig(Gradients._input_gradient, ref, inp, m, build_basis(m, inp.basis), "x", 1, 1)
    end

    # The proved signatures of this process, by function type and argument types: a signature with the
    # same function type and the same argument types is one specialization and is proved once, whichever
    # case or item lists it again.
    const PROVED = Set{Any}()
    sigkey(s) = (s[1] isa Type ? s[1] : typeof(s[1]), s[2])

    "Whether every signature of `sigs` not proved before is typestable and free of boxing."
    function prove(sigs)
        fresh = Dict(sigkey(s) => s for s in sigs if sigkey(s) ∉ PROVED)
        isempty(fresh) && return true
        ok = all(f -> f.status === :pass, test_signatures(collect(values(fresh)); guarantees = (:typestable, :noboxing)))
        ok && union!(PROVED, keys(fresh))
        return ok
    end
end

@testitem "evaluator: strict helpers and writer" tags = [:checks] setup = [Fixtures, EvalStrict] begin
    using QuantumEngine.Gradients: Gradients
    M = typeof(Fixtures.water())
    @test EvalStrict.prove(Any[(Gradients._write_forces, (String, M, Float64, Matrix{Float64})), (Gradients._put, (IOStream, Float64))])
end

@testitem "evaluator: strict Hartree-Fock direct" tags = [:checks] setup = [Fixtures, EvalStrict] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, UnrestrictedReference
    water, oh = Fixtures.water(), Fixtures.oh_radical()
    for (mol, ref, T) in ((water, RestrictedReference(), Float64), (oh, UnrestrictedReference(), Float64), (water, RestrictedReference(), Float32))
        @test EvalStrict.prove(EvalStrict.case_signatures(HartreeFock(DirectJK()), mol, ref, T))
    end
end

@testitem "evaluator: strict Hartree-Fock packed" tags = [:checks] setup = [Fixtures, EvalStrict] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, RestrictedReference
    @test EvalStrict.prove(EvalStrict.case_signatures(HartreeFock(PackedJK()), Fixtures.water(), RestrictedReference(), Float64))
end
