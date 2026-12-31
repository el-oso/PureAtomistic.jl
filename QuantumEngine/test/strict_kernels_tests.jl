# The proofs of inner functions that no other signature list names: type stable and unboxed for the argument types of real calls.

# The functional enters the second-order exchange-correlation terms by its family alone: two functionals of a family have the same argument types there,
# so the terms are compiled once for both.
@testitem "xc terms: judged, one set of types per family" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace, XCSecondWorkspace, XCFieldWorkspace
    using QuantumEngine.Gradients: Gradients
    using QuantumEngine.SCF: SCFResult, RestrictedReference, UnrestrictedReference
    using StrictModeTest: test_signatures
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    job(W, method) = W(resolve_functional(method, Float64), grid, bs, mol).job
    for W in (XCSecondWorkspace, XCFieldWorkspace)
        @test typeof(job(W, Val(:pbe)).workers) == typeof(job(W, Val(:blyp)).workers)
        @test typeof(job(W, Val(:pbe)).workers) != typeof(job(W, Val(:tpss)).workers)
    end
    I, M, A3, R, Gr = Vector{Int}, Matrix{Float64}, Array{Float64, 3}, UnitRange{Int}, typeof(grid)
    lda, second, field = job(XCSecondWorkspace, Val(:lda)), job(XCSecondWorkspace, Val(:tpss)), job(XCFieldWorkspace, Val(:tpss))
    potential = XCWorkspace(resolve_functional(Val(:pbe), Float64), grid, bs).job
    w, f = second.workers[1], field.workers[1]
    W, F, fam = typeof(w), typeof(f), Val{:mgga}
    sigs = Any[
        (DFT._reduce_slot!, (M, typeof(second.workers), Int)), (DFT._check_hessian_size, (M, Int)), (DFT._reduce_energy, (typeof(potential.workers),)),
        (DFT._field_basis_term!, (F, typeof(f.base.batch), I, I, R, Int, Int)), (DFT._field_weight_term!, (F, Gr, R)),
        (DFT._copy_stack!, (typeof(field.D), Int, A3)), (DFT._add_field_potential!, (A3, typeof(field.workers), Int, Int)),
        (Gradients._total_densities!, (M, M, M, M, SCFResult{RestrictedReference, 1, Float64})),
        (Gradients._total_densities!, (M, M, M, M, SCFResult{UnrestrictedReference, 2, Float64})),
    ]
    for (s, out, third) in ((Val{1}, w.base.out, f.base.out), (Val{2}, w.base.outu, f.base.outu))
        O, O3 = typeof(DFT._kernel_views(out, 1)), typeof(DFT._kernel_views(third, 1))
        push!(sigs, (DFT._vx_terms!, (W, O, Gr, I, I, Int, R, fam, s)), (DFT._hessian_terms!, (W, O, Gr, typeof(bs), I, M, Int, fam, s)))
        push!(sigs, (DFT._field_points!, (F, Gr, O3, R, fam, s)), (DFT._second_batch!, (typeof(lda.workers[1]), typeof(lda), Int, Int, s)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

# A call on a workspace takes it, and `close`, `park!` and `unpark!` refuse one that is taken.
@testitem "workspaces: take, park and close judged for each type" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: Integrals, ERIGradientWorkspace, ERIHessianWorkspace, FieldGradientWorkspace, JKResponseWorkspace, JKWorkspace, MDEngine,
        OneElectronWorkspace, PackedERI, PackedJKWorkspace, PerturbedWorkspace, PotentialDerivativeWorkspace, PotentialWorkspace, RIContext,
        ThreeCenterGradientWorkspace, boys!, park!, unpark!
    using StrictModeTest: test_signatures
    T = Float64
    E, B = MDEngine{T, typeof(boys!)}, typeof(boys!)
    R = RIContext{T, E}
    calls = [
        ERIHessianWorkspace{T, E}, FieldGradientWorkspace{T, E}, JKResponseWorkspace{T, E}, JKResponseWorkspace{T, PackedERI{T}}, JKWorkspace{T, E},
        OneElectronWorkspace{T, B}, PackedJKWorkspace{T}, PerturbedWorkspace{T, Integrals._RIFockScratch{T, R}}, R,
    ]
    loops = [ERIGradientWorkspace{T, E}, PotentialDerivativeWorkspace{T}, PotentialWorkspace{T}, ThreeCenterGradientWorkspace{T, E}]
    sigs = Any[]
    for W in [calls; loops]
        push!(sigs, (Integrals._acquire!, (W,)), (Integrals._release!, (W,)), (Integrals._on_workers, (typeof(close), W)))
        push!(sigs, (close, (W,)), (park!, (W,)), (unpark!, (W,)))
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    ws = OneElectronWorkspace(build_basis(Fixtures.h2(), "sto-3g"))
    Integrals._acquire!(ws)
    for f in (close, park!, unpark!)
        @test_throws "integrals: the OneElectronWorkspace is in use by another call; a workspace serves one call at a time" f(ws)
    end
    Integrals._release!(ws)
    @test isnothing(park!(ws)) && isnothing(unpark!(ws)) && isnothing(close(ws))
end

# The helpers that several modules share, and the functions that pass the densities of one or two spins on, for both numbers of spins.
@testitem "shared helpers: judged for one and two spins" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.Integrals: Integrals, MDEngine, boys!
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace, XCGradientWorkspace, XCSecondWorkspace, XCFieldWorkspace
    using QuantumEngine.SCF: SCF, KohnSham, KohnShamWord, PackedJK, RestrictedOpenReference, SCFResult, RestrictedReference, UnrestrictedReference
    using QuantumEngine: Correlation, Gradients, Response, Vibrations
    using StrictModeTest: test_signatures
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    pbe, tpss = resolve_functional(Val(:pbe), Float64), resolve_functional(Val(:tpss), Float64)
    V, M, A3, Is = Vector{Float64}, Matrix{Float64}, Array{Float64, 3}, UnitRange{Int}
    B, E, X = typeof(bs), MDEngine{Float64, typeof(boys!)}, typeof(XCWorkspace(pbe, grid, bs))
    G, W, F = (typeof(w(pbe, grid, bs, mol)) for w in (XCGradientWorkspace, XCSecondWorkspace, XCFieldWorkspace))
    slice, block = typeof(view(zeros(1, 1, 1), :, :, 1)), typeof(view(zeros(1, 1, 1), :, :, 1:1))
    # The terms of the Kohn–Sham words, with one slot.
    word, word_gradient, word_second = SCF.XCSumTerm{Float64, Tuple{Vector{X}}}, Gradients.XCSumGradient{Tuple{Vector{G}}}, SCF.XCSecondSum{Float64, Tuple{Vector{W}}}
    runs = (typeof(KohnSham(pbe, PackedJK())), typeof(KohnShamWord(1, PackedJK())))
    sigs = Any[
        (Integrals._top_atom, (B,)), (Integrals._lmax, (B,)), (Integrals._gradient_scratch, (E,)), (Integrals._field_scratch, (E,)),
        (Integrals._unpack_column!, (M, typeof(view(zeros(1, 1), :, 1:1)), Int)), (Integrals._pack_density!, (V, slice)), (DFT._ao_atoms, (B,)),
        (SCF._pt2_and_name, (Int,)), (SCF._each_slot, (typeof(close), Tuple{Vector{X}})), (close, (word_second,)),
    ]
    append!(sigs, [(close, (w,)) for w in (G, W, F)])
    for spec in (pbe, tpss), order in (Val{1}, Val{2}, Val{3}), out in (DFT._xc_outputs, DFT._xc_outputs_spin)
        push!(sigs, (out, (typeof(spec.functional), order, DFT.AOBatch{Float64}, Val{spec.family})))
    end
    for m in runs
        push!(sigs, (SCF._pt2_and_name, (m,)), (SCF._check_reference_method, (RestrictedOpenReference, m)), (Response._check_term, (m,)))
        push!(sigs, (Vibrations._check_scf_hessian, (m,)), (Correlation._pt2_scales, (m,)))
    end
    for t in (SCF.XCTerm{Float64, X}, word)
        push!(sigs, (SCF._pt2_and_name, (t,)), (SCF._add_xc!, (M, t, Int)), (SCF._xc_shares_memory, (M, t)), (SCF._on_xc, (typeof(close), t)))
        push!(sigs, (Gradients._refuse_pt2, (t,)), (Response._check_term, (t,)))
        append!(sigs, [(SCF._xc!, (t, NTuple{2, M}, Val{N})) for N in 1:2])
    end
    result = typeof(Gradients.GradientResult{Float64}(2))
    for (N, R) in ((1, RestrictedReference), (2, UnrestrictedReference))
        P = NTuple{N, M}
        push!(sigs, (SCF._total, (NTuple{N, A3},)), (Vibrations._leading, (NTuple{N, A3}, Int)))
        append!(sigs, [(Gradients._xc_terms!, (result, w, M, SCFResult{R, N, Float64})) for w in (G, word_gradient)])
        for w in (W, word_second)
            push!(sigs, (Vibrations._add_xc_fixed!, (M, w, P)), (Vibrations._add_xc_derivative!, (NTuple{N, block}, NTuple{N, A3}, w, P, Is)))
            push!(sigs, (Correlation._xc_potential_term!, (M, w, P, P)))
        end
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end
