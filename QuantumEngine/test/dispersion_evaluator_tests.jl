# The D3(BJ) dispersion in energies, gradients and Hessians: the evaluators and the jobs of input files each add it once, and `SCFResult` does not hold it.

@testmodule D3Run begin
    using QuantumEngine
    using QuantumEngine.Dispersion: D3BJ, D3Workspace, d3_parameters, dispersion_gradient!
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, SCFOptions

    const OPTIONS = SCFOptions(energy_tol = 1.0e-11, commutator_tol = 1.0e-9, max_iterations = 200)
    ks(word; grid = grid_level_spec(0)) = KohnSham(resolve_functional(Val(word)), PackedJK(); grid)
    evaluator(method, basis = "sto-3g"; kw...) = Evaluator(method, basis; scf_options = OPTIONS, kw...)

    # The D3 energy and gradient alone.
    function alone(word::Symbol, mol)
        G = zeros(3, length(mol.atoms))
        E = dispersion_gradient!(G, D3Workspace{Float64}(mol), d3_parameters(word), mol)
        return E, G
    end
end

@testitem "dispersion: evaluator" setup = [Fixtures, D3Run] tags = [:checks] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, KohnShamWord, KOHN_SHAM_WORDS, SolvationOptions, WithSolvation
    using QuantumEngine.Dispersion: D3BJ, d3_parameters
    mol = Fixtures.water()
    word = findfirst(==(Val(:pbe)), KOHN_SHAM_WORDS)
    for (method, name) in (
            (HartreeFock(PackedJK()), :hf), (D3Run.ks(:pbe), :pbe), (KohnShamWord(word, PackedJK()), :pbe),
            (WithSolvation(HartreeFock(PackedJK()), SolvationOptions(; model = :cpcm)), :hf),
        )
        (E1, G1), (E0, G0) = D3Run.evaluator(method; dispersion = true)(mol), D3Run.evaluator(method)(mol)
        E, G = D3Run.alone(name, mol)
        println("dispersion $(name): with − without − D3: ΔE $(E1 - E0 - E), max |ΔG| $(maximum(abs, G1 - G0 - G)), D3 $(E)")
        # Class (b): the two runs are the same operations, so the differences are the rounding of one addition.
        @test abs(E1 - E0 - E) <= 4 * eps(abs(E0))
        @test maximum(abs, G1 - G0 - G) <= 8 * eps() * maximum(abs, G0)
        @test E < -1.0e-5
    end
    given = D3Run.evaluator(HartreeFock(PackedJK()); dispersion = d3_parameters(:pbe))
    E, = D3Run.alone(:pbe, mol)
    @test abs(given(mol)[1] - D3Run.evaluator(HartreeFock(PackedJK()))(mol)[1] - E) <= 4 * eps(80.0)
    @test_throws "dispersion: no D3(BJ) parameters are known for the method lda" D3Run.evaluator(D3Run.ks(:lda); dispersion = true)
    # A Kohn–Sham method without a functional is Hartree–Fock.
    @test D3Run.evaluator(D3Run.ks(:rhf); dispersion = true).dispersion[1] === d3_parameters(:hf)
end

@testitem "dispersion: double hybrid" setup = [Fixtures, D3Run] tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator
    mol = Fixtures.h2()
    (E1, G1), (E0, G0) = MP2Evaluator(D3Run.evaluator(D3Run.ks(:b2plyp); dispersion = true))(mol), MP2Evaluator(D3Run.evaluator(D3Run.ks(:b2plyp)))(mol)
    E, G = D3Run.alone(:b2plyp, mol)
    @test abs(E1 - E0 - E) <= 4 * eps(abs(E0)) && E < 0
    @test maximum(abs, G1 - G0 - G) <= 8 * eps() * max(maximum(abs, G0), 1.0e-2)
    # MP2 has no published parameters; given ones are taken.
    hf(d) = D3Run.evaluator(QuantumEngine.SCF.HartreeFock(QuantumEngine.SCF.PackedJK()); dispersion = d)
    @test_throws "dispersion: no D3(BJ) parameters are known for the method mp2" MP2Evaluator(hf(true))
    given = MP2Evaluator(hf(D3Run.d3_parameters(:pbe)))(mol)[1] - MP2Evaluator(hf(false))(mol)[1]
    @test abs(given - D3Run.alone(:pbe, mol)[1]) <= 8 * eps(abs(E0))
    @test only(MP2Evaluator(hf(D3Run.d3_parameters(:hf))).ev.dispersion) === D3Run.d3_parameters(:hf)
end

@testitem "dispersion: total gradient fd" setup = [FDHessian, D3Run] tags = [:checks] begin
    using QuantumEngine.DFT: AtomicGridSpec
    # Two water molecules, 2.9 Å between the oxygen atoms, every atom off the symmetry elements (Å).
    s = QuantumEngine.Units.ANGSTROM_TO_BOHR
    dimer = Molecule(
        [
            Atom("O", s .* [0.02, -0.01, 0.0]), Atom("H", s .* [0.95, 0.05, 0.11]), Atom("H", s .* [-0.25, 0.9, -0.08]),
            Atom("O", s .* [2.9, 0.1, 0.15]), Atom("H", s .* [3.2, -0.7, 0.55]), Atom("H", s .* [3.35, 0.8, 0.5]),
        ]
    )
    ev = D3Run.evaluator(D3Run.ks(:pbe; grid = AtomicGridSpec(20, 50)); dispersion = true)
    function moved(x, h)
        a, k = fldmod1(x, 3)
        return Molecule([n == a ? Atom(b.symbol, [b.position[i] + h * (i == k) for i in 1:3]) : b for (n, b) in enumerate(dimer.atoms)])
    end
    E0, G = ev(dimer)
    # The rounding of the energy: a sum over the `20 · 50` points of every atom.
    δ, h = 1000 * 6 * eps() * abs(E0), 2.0e-3
    ratios = map((1, 11, 15)) do x
        D(t) = (ev(moved(x, t))[1] - ev(moved(x, -t))[1]) / 2t
        R, bound = FDHessian.fd_reference(D(h), D(2h), D(4h), δ, h)
        part = D3Run.alone(:pbe, dimer)[2][x]
        println("dispersion gradient, coordinate $(x): G − R = $(G[x] - R), bound $(bound), D3 part $(part)")
        @test abs(G[x] - R) < bound
        abs(part) / bound
    end
    # Without the dispersion the gradient would miss the reference.
    @test maximum(ratios) > 2
end

@testitem "dispersion: component" setup = [Fixtures, D3Run] tags = [:checks] begin
    using QuantumEngine.Gradients: gradient
    using QuantumEngine.SCF: SCFState, resume_scf, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference
    using QuantumEngine.DFT: grid_level_spec
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    word = findfirst(==(Val(:pbe)), KOHN_SHAM_WORDS)
    for method in (D3Run.ks(:pbe), KohnShamWord(word, PackedJK(); grid = grid_level_spec(0)))
        st = SCFState(RestrictedReference(), mol, bs, method; options = D3Run.OPTIONS)
        r = resume_scf(st)
        close(st)
        res, plain = gradient(mol, bs, r, st.builder; dispersion = true), gradient(mol, bs, r, st.builder)
        _, G = D3Run.alone(:pbe, mol)
        @test isapprox(res.total, sum(values(res.components)); atol = 1.0e-13)
        @test all(isapprox.(res.components.dispersion, G; rtol = 8 * eps()))
        @test all(iszero, plain.components.dispersion)
        @test maximum(abs, res.total - plain.total - G) <= 8 * eps() * maximum(abs, plain.total)
    end
end

@testitem "dispersion: input" setup = [Fixtures, D3Run, InputRef] tags = [:checks] begin
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Gradients: gradient_from_input
    using QuantumEngine.Units: HARTREE_TO_EV
    geometry = "geometry angstrom\nO 0 0 0\nH 0 0.8 0.6\nH 0.1 -0.75 0.62\nend\n"
    text(method) = geometry * "basis sto-3g\ngrid_level 0\nscf_convergence 1e-10\nmethod $(method)\n"
    # The energy, its line in the log and the summary, for a method of every kind that has parameters.
    for (method, name) in (("hf", :hf), ("pbe", :pbe), ("b2plyp", :b2plyp)), line in ("dispersion true\n", "vdw_kernel d3bj\n")
        inp = parse_inp(text(method) * line).input
        s, r, log = run_input(inp)
        s0, r0, log0 = run_input(parse_inp(text(method)).input)
        E, = D3Run.alone(name, molecule(inp))
        @test isapprox(s.dispersion_energy, E; rtol = 8 * eps()) && iszero(s0.dispersion_energy)
        @test abs(s.energy - s0.energy - E) <= 4 * eps(abs(s0.energy))
        @test isapprox(r.energy, r0.energy; rtol = 8 * eps())
        printed = match(r"^  Disp Energy: {3}(.{20}) Hartree$"m, log)
        @test abs(parse(Float64, printed[1]) - E) <= 0.51e-12
        @test !occursin("Disp Energy", log0)
    end
    # Asked for twice it is added once.
    twice = run_input(parse_inp(text("pbe") * "dispersion true\nvdw_kernel d3bj\n").input)[1]
    @test isapprox(twice.dispersion_energy, D3Run.alone(:pbe, molecule(parse_inp(text("pbe")).input))[1]; rtol = 8 * eps())
    mktempdir() do dir
        # A restart: the checkpoint holds the energy of the SCF.
        checkpoint = joinpath(dir, "w.qchk")
        inp = parse_inp(text("pbe") * "dispersion true\n").input
        cold, r, = run_input(inp)
        QuantumEngine.SCF.write_checkpoint(checkpoint, r, molecule(inp), build_basis(molecule(inp), "sto-3g"))
        warm = run_input(mk(molecule(inp); basis = "sto-3g", method = inp.method, grid_level = 0, scf_convergence = 1.0e-10, dispersion = true, checkpoint, load_checkpoint = true))[1]
        # Class (c): two SCF runs converged to 1e-10 Ha.
        @test abs(warm.energy - cold.energy) < 1.0e-9 && isapprox(warm.dispersion_energy, cold.dispersion_energy; rtol = 8 * eps())
        path, out = joinpath(dir, "w.inp"), joinpath(dir, "forces.xyz")
        # The force output.
        write(path, text("pbe"))
        plain = gradient_from_input(path; output = out)
        write(path, text("pbe") * "dispersion true\n")
        res = gradient_from_input(path; output = out)
        inp = QuantumEngine.Input.parse_input(path).input
        E, G = D3Run.alone(:pbe, molecule(inp))
        @test maximum(abs, res.total - plain.total - G) < 1.0e-12
        @test all(isapprox.(res.components.dispersion, G; rtol = 8 * eps()))
        @test abs(parse(Float64, match(r"energy=(\S+)", readlines(out)[2])[1]) / HARTREE_TO_EV - run_input(inp)[1].energy) < 1.0e-9
        # The optimization: its last energy is that of the input at the optimized geometry.
        write(path, text("pbe") * "dispersion true\nrun_mode opt\n")
        r = optimize_from_input(path)
        inp = QuantumEngine.Input.parse_input(path).input
        at_minimum = Molecule([Atom(a.symbol, r.geometry[:, k]) for (k, a) in enumerate(inp.atoms)])
        E, = D3Run.evaluator(D3Run.ks(:pbe); dispersion = true)(at_minimum)
        println("dispersion optimization: converged $(r.converged), E − evaluator $(r.energy - E)")
        @test r.converged && abs(r.energy - E) < 1.0e-8
        # The trajectory read back.
        frame = readlines(joinpath(dir, "w.xyz"))[(end - 2):end]
        @test maximum(abs, reduce(hcat, [parse.(Float64, split(l)[2:4]) for l in frame]) .* QuantumEngine.Units.ANGSTROM_TO_BOHR - r.geometry) < 1.0e-6
    end
end

@testitem "dispersion: refused" setup = [Fixtures, InputRef] tags = [:checks] begin
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Gradients: gradient_from_input
    using QuantumEngine.Input: B97X_D_DISP, D2, D3, D3BJ, VV10
    text(method) = "geometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\nbasis sto-3g\nmethod $(method)\ndispersion true\nmax_iterations 1\nscf_convergence 1e-12\n"
    # One iteration cannot converge, so a refusal after the SCF would show as `SCFNotConverged`.
    for (word, name) in (("lda", "lda"), ("mp2", "mp2"), ("ccsd", "ccsd"), ("rpa", "rpa"))
        @test_throws "dispersion: no D3(BJ) parameters are known for the method $(name)" run_input(parse_inp(text(word)).input)
    end
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, text("lda"))
        for run in (gradient_from_input, optimize_from_input)
            @test_throws "dispersion: no D3(BJ) parameters are known for the method lda" run(path; output = joinpath(dir, "out"))
        end
    end
    for (kernel, word) in ((D2, "d2"), (D3, "d3"), (B97X_D_DISP, "b97x-d"), (VV10, "vv10"))
        expect_section(() -> run_input(mk(Fixtures.h2(); vdw_kernel = kernel)), "14-embedding §dispersion")
        @test_throws "the van der Waals kernel $(word) is requested" run_input(mk(Fixtures.h2(); vdw_kernel = kernel))
    end
    # An element without reference data, on every path before the SCF.
    ra = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("Ra", [0.0, 0.0, 4.0]), Atom("H", [0.0, 0.0, 8.0])])
    options = QuantumEngine.SCF.SCFOptions(max_iterations = 1)
    ev = QuantumEngine.Gradients.Evaluator(QuantumEngine.SCF.HartreeFock(QuantumEngine.SCF.DirectJK()), "ano-rcc"; scf_options = options, dispersion = true)
    message = "dispersion: there are no D3 reference data for Ra (atom 2, Z = 88)"
    @test_throws message ev(ra)
    @test_throws message QuantumEngine.Vibrations.hessian(ev, ra)
    @test_throws message run_input(mk(ra; basis = "ano-rcc", max_iterations = 1, dispersion = true))
end

@testitem "dispersion: hessian job" setup = [D3Run] tags = [:checks] begin
    using QuantumEngine.Dispersion: D3Workspace, d3_parameters, dispersion_hessian!
    using QuantumEngine.Vibrations: freq_from_input, hessian
    text = "geometry angstrom\nO 0 0 0\nH 0 0.8 0.6\nH 0.1 -0.75 0.62\nend\nbasis sto-3g\nmethod hf\nscf_convergence 1e-10\nrun freq\n"
    mol = QuantumEngine.Input.molecule(parse_inp(text).input)
    ev(; kw...) = D3Run.evaluator(QuantumEngine.SCF.HartreeFock(QuantumEngine.SCF.PackedJK()); kw...)
    with, without = hessian(ev(; dispersion = true), mol), hessian(ev(), mol)
    H = dispersion_hessian!(zeros(9, 9), D3Workspace{Float64}(mol; hessian = true), d3_parameters(:hf), mol)
    E, G = D3Run.alone(:hf, mol)
    println("dispersion hessian: max |ΔH − D3| $(maximum(abs, with.hessian - without.hessian - H)), max |D3| $(maximum(abs, H))")
    # Class (b): the same operations up to one more addition per element.
    @test maximum(abs, with.hessian - without.hessian - H) <= 64 * eps() * maximum(abs, without.hessian)
    @test abs(with.energy - without.energy - E) <= 4 * eps(abs(without.energy))
    @test maximum(abs, with.gradient - without.gradient - G) <= 64 * eps() * maximum(abs, without.gradient)
    mktempdir() do dir
        path = joinpath(dir, "w.inp")
        write(path, text * "dispersion true\n")
        a = freq_from_input(path)
        # Class (c): two SCF and response solutions; the dispersion alone is larger.
        @test maximum(abs, a.hessian.hessian - with.hessian) < 1.0e-6 < maximum(abs, H) / 10
    end
end
