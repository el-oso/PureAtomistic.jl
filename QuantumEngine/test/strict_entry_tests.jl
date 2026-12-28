# The entry points of the commands and the inner loops of the Fock build, the integrals, the exchange-correlation batch, the gradient and
# the second derivatives are judged by StrictMode's scan over the specializations that small runs compile: `:typestable` and `:noboxing` on
# every function named below, and `:noalloc` on the ones whose names end in `!`. The whole-package scan of `strict/check.jl` judges the
# rest and runs only when started by hand.
@testitem "entry points and hot kernels: judged" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: SCFOptions, HartreeFock, KohnSham, PackedJK, RIJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.Response: polarizability
    using StrictMode, StrictModeTest
    using StrictMode: audit
    StrictMode.assert_enabled()
    mol = Fixtures.h2_rhf_sto3g_min()
    options = SCFOptions(; energy_tol = 1.0e-10)
    aux = build_basis(mol, "def2-universal-jkfit")
    pbe = KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(1))
    # Compiles the paths of the names below: the unfitted and the fitted Fock build, the Kohn-Sham batch, the gradient, the second derivatives
    # and the response.
    for method in (HartreeFock(PackedJK()), HartreeFock(RIJK(aux)), pbe)
        hessian(Evaluator(method, "sto-3g"; scf_options = options, aux_basis = "def2-universal-jkfit"), mol)
    end
    polarizability(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = options), mol)

    P = QuantumEngine
    entries = (
        (P.SCF, [:run_scf, :fock_builder, :fock!]),
        (P.Integrals, [:jk!, :coulomb!, :exchange!, :eri_shell_quartet!, :_quartets!, :three_center!, :ri_coulomb!, :ri_exchange!, :kinetic!, :overlap, :core_hamiltonian, :eri_gradient_contract!]),
        (P.DFT, [:build_grid, :xc_energy_potential!, :evaluate_aos!, :density!, :_xc_batch!]),
        (P.Gradients, [:gradient, :gradient!, :two_electron_gradient!, :one_electron_gradient!, :_xc_terms!]),
        (P.Vibrations, [:hessian]),
        (P.Response, [:polarizability]),
    )
    # A name that no function carries would judge nothing.
    @test [(nameof(M), n) for (M, names) in entries for n in names if !isdefined(M, n)] == Tuple{Symbol, Symbol}[]
    failed = String[]
    for (M, names) in entries
        only = Regex("^(" * join(names, "|") * ")\$")
        bang = Regex("^(" * join(filter(n -> endswith(string(n), "!"), names), "|") * ")\$")
        for (guarantees, names, rx) in (((:typestable, :noboxing), names, only), ((:noalloc,), filter(n -> endswith(string(n), "!"), names), bang))
            isempty(names) && continue
            findings = audit(M; sweep = true, guarantees, dispatch_suggest = false, only = rx)
            append!(failed, ["$(nameof(M)).$(f.func)$(f.signature): $(f.guarantee) $(f.code)" for f in findings if f.status === :fail])
        end
    end
    @test isempty(failed)
    isempty(failed) || println.(failed)
end
