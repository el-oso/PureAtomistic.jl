# The evaluator of `Gradients` (energy and gradient of a Hartree-Fock method on a molecule, with the
# warm start between calls), the gradient of an input file with its extended XYZ output, and the
# methods whose gradient is not built.

@testmodule EvalRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFOptions, HartreeFock, DirectJK, PackedJK, RIJK
    using QuantumEngine.Gradients: Evaluator

    export tight, minimal_extxyz

    """Whether every entry of `a` and `b` agrees within 8 eps: two runs of one computation differ by the order of a few sums at most."""
    same(a, b) = axes(a) == axes(b) && all(isapprox.(a, b; rtol = 8 * eps(eltype(a))))

    "The tolerances of the finite-difference items."
    tight(; kw...) = SCFOptions(; max_iterations = 200, energy_tol = 1.0e-12, commutator_tol = 1.0e-9, density_tol = 1.0e-10, kw...)

    """
        minimal_extxyz(path) -> (energy, species, positions, forces)

    The frame of the extended XYZ file `path` with the columns `species pos forces`: the comment line's
    `energy`, and the atoms' species and `3 × n` positions and forces.
    """
    function minimal_extxyz(path)
        lines = readlines(path)
        n = parse(Int, lines[1])
        occursin("Properties=species:S:1:pos:R:3:forces:R:3", lines[2]) || error("unexpected columns: $(lines[2])")
        energy = parse(Float64, match(r"energy=(\S+)", lines[2]).captures[1])
        species = String[]
        pos, frc = zeros(3, n), zeros(3, n)
        for i in 1:n
            f = split(lines[2 + i])
            push!(species, f[1])
            pos[:, i] = parse.(Float64, f[2:4])
            frc[:, i] = parse.(Float64, f[5:7])
        end
        return energy, species, pos, frc
    end
end

@testitem "evaluator: matches gradient" setup = [Fixtures, TwoElectron, HFGrad, EvalRef] begin
    using QuantumEngine.SCF: SCFOptions, HartreeFock, DirectJK, PackedJK, RestrictedReference, UnrestrictedReference
    using QuantumEngine.Gradients: Evaluator
    water, oh = Fixtures.water(), Fixtures.oh_radical()
    for (mol, path, ref, hm) in (
            (water, :direct, RestrictedReference(), HartreeFock(DirectJK())),
            (water, :packed, RestrictedReference(), HartreeFock(PackedJK())),
            (water, :rijk, RestrictedReference(), HartreeFock(QuantumEngine.SCF.RIJK(TwoElectron.aux_for(water)))),
            (water, :rij, RestrictedReference(), HartreeFock(QuantumEngine.SCF.RIJ(TwoElectron.aux_for(water)))),
            (water, :rik, RestrictedReference(), HartreeFock(QuantumEngine.SCF.RIK(TwoElectron.aux_for(water)))),
            (oh, :direct, UnrestrictedReference(), HartreeFock(DirectJK())),
            (oh, :rijk, UnrestrictedReference(), HartreeFock(QuantumEngine.SCF.RIJK(TwoElectron.aux_for(oh)))),
        )
        ev = Evaluator(hm, "6-31g"; scf_options = EvalRef.tight())
        E, G = ev(mol)
        res, scf = HFGrad.hf_gradient(mol, path; ref, basis = "6-31g")
        @test EvalRef.same(E, scf.energy)
        @test EvalRef.same(G, res.total)
        @test size(G) == (3, length(mol.atoms))
        @test ev.iterations == scf.iterations
    end
end

@testitem "evaluator: reads its basis files once" setup = [EvalRef] begin
    using QuantumEngine
    using QuantumEngine.Basis: BasisFile, build_basis
    using QuantumEngine.Errors: BasisError
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, RIJK
    using QuantumEngine.System: Atom, Molecule
    h2(d) = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, d])])
    heh = Molecule([Atom("He", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.5])]; charge = 1)
    mols = (h2(1.4), h2(1.5), heh, h2(1.4))
    data = joinpath(pkgdir(QuantumEngine), "data", "basis_sets")
    aux = build_basis(h2(1.4), "def2-universal-jkfit")
    mktempdir() do dir
        # A directory that holds the two basis files only until the evaluator is built, with the 6-31G set under the name
        # `sto-3g`: a call that read the file again by its name would find the package's STO-3G and give another energy.
        for method in (HartreeFock(PackedJK()), HartreeFock(RIJK(aux)))
            for (name, from) in (("sto-3g", "6-31g"), ("def2-universal-jkfit", "def2-universal-jkfit"))
                cp(joinpath(data, from * ".gbs"), joinpath(dir, name * ".gbs"))
            end
            ev = withenv("QUANTUM_ENGINE_BASIS_DIR" => dir) do
                Evaluator(method, "sto-3g")
            end
            @test dirname(ev.basis.file) == dir && ev.basis.name == "sto-3g"
            @test [dirname(f.file) for f in ev.aux] == (method.jk isa PackedJK ? String[] : [dir])
            foreach(f -> rm(joinpath(dir, f)), readdir(dir))
            # The energies and gradients of 6-31G at moved atoms and for other elements, and not those of an evaluator of the
            # package's STO-3G.
            ref, other = Evaluator(method, "6-31g"), Evaluator(method, "sto-3g")
            for mol in mols
                E, G = ev(mol)
                Eref, Gref = ref(mol)
                @test EvalRef.same(E, Eref) && EvalRef.same(G, Gref)
                @test abs(E - other(mol)[1]) > 1.0e-3
            end
        end
        # The sets of one file on two molecules are those `build_basis` reads anew; a basis without the element is an error.
        file = BasisFile("6-31g")
        for mol in (h2(1.4), heh), T in (Float64, Float32)
            a, b = build_basis(mol, file, T), build_basis(mol, "6-31g", T)
            @test a.name == b.name && a.nao == b.nao && length(a.shells) == length(b.shells)
            @test all(((s, t),) -> EvalRef.same(s.center, t.center) && EvalRef.same(s.exponents, t.exponents) && EvalRef.same(s.coefficients, t.coefficients), zip(a.shells, b.shells))
        end
        @test_throws BasisError build_basis(Molecule([Atom("U", [0.0, 0.0, 0.0])]), file, Float64)
        @test_throws BasisError Evaluator(HartreeFock(PackedJK()), "no-such-basis")
    end
end

@testitem "run_workers: small work" begin
    using QuantumEngine.Basis: build_basis
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.SCF: HartreeFock, KohnSham, PackedJK, DirectJK, RIJK, WithField, WithSolvation, SolvationOptions, run_workers, SHARED_QUARTETS
    using QuantumEngine.System: Atom, Molecule
    using StaticArrays: SVector
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
    chain(n) = Molecule([Atom("H", [0.0, 0.0, 1.8k]) for k in 1:n]; multiplicity = isodd(n) ? 2 : 1)
    hf = HartreeFock(PackedJK())
    # The rule counts shells: `p (p + 1) / 2` quartets for the `p = n (n + 1) / 2` pairs of `n` shells, 55 for 4 and 120 for 5.
    for n in 1:7
        p = n * (n + 1) ÷ 2
        @test run_workers(hf, build_basis(chain(n), "sto-3g"), 4) == (p * (p + 1) ÷ 2 < SHARED_QUARTETS ? 1 : 4)
    end
    bs = build_basis(h2, "sto-3g")
    @test run_workers(HartreeFock(DirectJK()), bs, 4) == run_workers(WithField(hf, SVector(0.0, 0.0, 0.01)), bs, 4) == run_workers(WithSolvation(hf, SolvationOptions()), bs, 4) == 1
    # A grid, a fitted path and a solvent are work to share, however few the shells.
    lda = KohnSham(resolve_functional(Val(:lda), Float64), PackedJK())
    for m in (lda, HartreeFock(RIJK(build_basis(h2, "def2-universal-jkfit"))), WithSolvation(hf, SolvationOptions(; model = :cpcm)))
        @test run_workers(m, bs, 4) == 4
    end
end

@testitem "evaluator: workers of small work" setup = [EvalRef] begin
    using QuantumEngine.Basis: build_basis
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.IO: Logger, Normal
    using QuantumEngine.SCF: SCF, CoreGuess, HartreeFock, PackedJK
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Vibrations: hessian
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
    hf, bs = HartreeFock(PackedJK()), build_basis(h2, "sto-3g")
    # H2 with at most 4 workers is H2 with 1, also in a process with fewer than 4 threads.
    one, four = Evaluator(hf, "sto-3g"), Evaluator(hf, "sto-3g"; nworkers = 4)
    (E1, G1), (E4, G4) = one(h2), four(h2)
    @test EvalRef.same(E4, E1) && EvalRef.same(G4, G1) && four.workers == 1 && four.nworkers == 4
    @test EvalRef.same(hessian(four, h2).hessian, hessian(one, h2).hessian)
    # The result of a call is kept until the next one, which starts from its arrays and does not write to them.
    kept = only(four.last1)
    arrays(r) = map(copy, (r.density..., r.mo_coefficients..., r.occupations..., r.mo_energies...))
    before = arrays(kept)
    four(Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.5])]))
    @test arrays(kept) == before && only(four.last1) !== kept
    # The unrestricted reference and another guess reach the same H2.
    u = Evaluator(hf, "sto-3g"; unrestricted = true, guess = CoreGuess())
    E, G = u(h2)
    @test isempty(u.guess1) && length(u.guess2) == 1
    @test isapprox(E, E1; atol = 1.0e-8) && isapprox(G, G1; atol = 1.0e-6)
    @test isapprox(hessian(u, h2).hessian, hessian(one, h2).hessian; atol = 1.0e-5)
    # The run of an input logs a smaller number than it was given.
    inp = QuantumEngine.Input.parse_inp("basis sto-3g\nmethod rhf\ngeometry bohr\nH 0 0 0\nH 0 0 1.4\nend\n"; source = "h2.inp").input
    # The log is a file, as in a run, so that this and "analysis input: h2" compile the input path once.
    text = mktemp() do path, log
        SCF.scf_from_input(r -> nothing, inp, h2, bs, Logger(devnull, log; verbosity = Normal); nworkers = 4)
        read(path, String)
    end
    @test occursin("scf: 1 of at most 4 workers: the basis set has 2 shells\n", text)
end

@testitem "evaluator: warm start" setup = [Fixtures, TwoElectron, HFGrad, EvalRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK
    using QuantumEngine.Gradients: Evaluator
    water = Fixtures.water()
    moved = HFGrad.moved(water, 1, 3, 1.0e-3)
    opts = EvalRef.tight()
    ev = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = opts)
    ev(water)
    cold_first = ev.iterations
    E_warm, G_warm = ev(moved)
    warm = ev.iterations
    cold = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = opts)
    E_cold, G_cold = cold(moved)
    println("evaluator warm start: iterations cold = $(cold.iterations), warm = $(warm), first = $(cold_first); |ΔE| = $(abs(E_warm - E_cold))")
    @test warm < cold.iterations
    @test abs(E_warm - E_cold) <= opts.energy_tol
    @test maximum(abs, G_warm - G_cold) <= 1.0e-8
    # Another atom list starts cold.
    ev(Fixtures.h2())
    fresh = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = opts)
    fresh(Fixtures.h2())
    @test ev.iterations == fresh.iterations
end

@testitem "evaluator: unconverged" setup = [Fixtures, EvalRef] begin
    using QuantumEngine: SCFNotConverged
    using QuantumEngine.SCF: SCFOptions, HartreeFock, DirectJK
    using QuantumEngine.Gradients: Evaluator
    ev = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = EvalRef.tight(max_iterations = 1))
    @test_throws SCFNotConverged ev(Fixtures.water())
    @test isempty(ev.symbols) && isempty(ev.guess1)
end

@testitem "evaluator: path and memory" setup = [Fixtures, TwoElectron, EvalRef] begin
    using QuantumEngine.SCF: HartreeFock, RIJK
    using QuantumEngine.Gradients: Evaluator
    water = Fixtures.water()
    method = HartreeFock(RIJK(TwoElectron.aux_for(water)))
    ev = Evaluator(method, "6-31g"; scf_options = EvalRef.tight())
    E, G = ev(water)
    @test ev.path == "RIJK: SCF in core, gradient in core"
    # A limit below the three-center tensor selects the blocked forms, with the same energy and gradient.
    blocked = Evaluator(method, "6-31g"; scf_options = EvalRef.tight(), memory_limit_bytes = 600_000)
    Eb, Gb = blocked(water)
    println("evaluator path: $(blocked.path); |ΔE| = $(abs(E - Eb)), max |ΔG| = $(maximum(abs, G - Gb))")
    @test occursin("blocked", blocked.path)
    @test abs(E - Eb) <= 1.0e-10
    @test maximum(abs, G - Gb) <= 1.0e-8
end

@testitem "evaluator: kohn-sham" setup = [Fixtures, TwoElectron, EvalRef] begin
    using QuantumEngine.SCF: SCFState, resume_scf, KohnSham, RestrictedReference, UnrestrictedReference
    using QuantumEngine.DFT: resolve_functional
    using QuantumEngine.Gradients: gradient, Evaluator
    water, oh = Fixtures.water(), Fixtures.oh_radical()
    # The Kohn-Sham radical's commutator stalls near 4e-9 at the tolerances of the finite-difference items.
    opts = QuantumEngine.SCF.SCFOptions(; max_iterations = 200, energy_tol = 1.0e-8)
    for (mol, ref, path) in ((water, RestrictedReference(), :direct), (water, RestrictedReference(), :rijk), (oh, UnrestrictedReference(), :direct))
        m = KohnSham(resolve_functional(Val(:pbe), Float64), TwoElectron.path_of(path, mol))
        ev = Evaluator(m, "6-31g"; scf_options = opts)
        E, G = ev(mol)
        bs = build_basis(mol, "6-31g")
        st = SCFState(ref, mol, bs, m; options = opts)
        scf = resume_scf(st)
        res = gradient(mol, bs, scf, st.builder)
        close(st)
        @test EvalRef.same(E, scf.energy)
        @test EvalRef.same(G, res.total)
        @test any(!iszero, res.components.xc)
    end
end

@testitem "evaluator: decorators not built" setup = [Fixtures] begin
    using QuantumEngine: NotImplemented
    using QuantumEngine.SCF: HartreeFock, DirectJK, WithField
    using QuantumEngine.Gradients: Evaluator
    using StaticArrays: SVector
    @test_throws NotImplemented Evaluator(WithField(HartreeFock(DirectJK()), SVector(0.0, 0.0, 0.01)), "6-31g")
    @test_throws "WithField method is not built" Evaluator(WithField(HartreeFock(DirectJK()), SVector(0.0, 0.0, 0.01)), "6-31g")
end

@testitem "gradient from input: extxyz" setup = [Fixtures, EvalRef] begin
    using QuantumEngine: NotImplemented
    using QuantumEngine.Units: HARTREE_TO_EV, BOHR_TO_ANGSTROM
    using QuantumEngine.SCF: SCF, KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    using QuantumEngine.Gradients: Evaluator, GradientResult, gradient_from_input
    text = """
    charge 0
    multiplicity 1

    geometry angstrom
    O  0.0000  0.0000  0.1173
    H  0.0000  0.7572 -0.4692
    H  0.0000 -0.7572 -0.4692
    end

    basis 6-31g
    method pbe
    scf_convergence 1e-10
    max_iterations 100
    """
    mktempdir() do dir
        inp_path, out = joinpath(dir, "water.inp"), joinpath(dir, "water.extxyz")
        write(inp_path, text)
        res = gradient_from_input(inp_path; output = out)
        @test res isa GradientResult{Float64}
        energy, species, pos, frc = EvalRef.minimal_extxyz(out)
        inp = QuantumEngine.Input.parse_input(inp_path).input
        mol = QuantumEngine.Input.molecule(inp)
        o = SCF._input_options(Float64, inp, 13, 1, 512_000_000, false)
        m = KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(inp.grid_level))
        E, G = Evaluator(m, "6-31g"; scf_options = o)(mol)
        # The input runs the word method and the evaluator the functional-typed method on one grid: the two
        # agree to the SCF's convergence (class (b), energy within 1e-9 Ha, gradient within 1e-7 Ha/bohr).
        @test isapprox(res.total, G; atol = 1.0e-7)
        @test any(!iszero, res.components.xc)
        # The file holds the result in eV and eV/Å, with the digits of a Float64.
        @test isapprox(energy, E * HARTREE_TO_EV; atol = 1.0e-9 * HARTREE_TO_EV)
        @test EvalRef.same(frc, (-res.total .* HARTREE_TO_EV) ./ BOHR_TO_ANGSTROM)
        @test isapprox(frc, (-G .* HARTREE_TO_EV) ./ BOHR_TO_ANGSTROM; atol = 1.0e-7 * HARTREE_TO_EV / BOHR_TO_ANGSTROM)
        @test species == [a.symbol for a in mol.atoms]
        @test EvalRef.same(pos, reduce(hcat, [a.position .* BOHR_TO_ANGSTROM for a in mol.atoms]))
        # The forces of a free molecule sum to zero.
        @test maximum(abs, sum(frc; dims = 2)) <= 1.0e-8
        # Inputs whose energy the gradient does not differentiate are refused before any SCF, and no file is
        # written.
        rm(out)
        for refused in (
                replace(text, "method pbe" => "method bws2"), text * "electric_field 0 0 0.01\n", replace(text, "method pbe" => "method rohf"),
                "hubbard\nO 4.0\nend\n" * replace(text, "basis 6-31g" => "basis 6-31g*"),
            )
            write(inp_path, refused)
            @test_throws NotImplemented gradient_from_input(inp_path; output = out)
            @test !isfile(out)
        end
        write(inp_path, text * "vdw_kernel d3\n")
        @test_throws "the van der Waals kernel d3 is requested" gradient_from_input(inp_path; output = out)
        @test !isfile(out)
        @test_throws "would overwrite the input file" gradient_from_input(inp_path; output = inp_path)
        @test read(inp_path, String) == text * "vdw_kernel d3\n"
    end
end

@testitem "gradient from input: unrestricted and density-fitted" setup = [Fixtures, EvalRef, EvalStrict] begin
    using QuantumEngine.Units: HARTREE_TO_EV, BOHR_TO_ANGSTROM
    using QuantumEngine.SCF: SCF, HartreeFock, PackedJK, RIJ, RIJK, RIK
    using QuantumEngine.Gradients: Evaluator, gradient_from_input
    # Each input asks for a reference and a J/K path; the evaluator of the same method on the same molecule
    # gives the same energy and gradient, and the file holds them in eV and eV/Å.
    for (mol, method, extra, jk) in (
            (:oh, "uhf", "", PackedJK()),
            (:water, "hf", "density_fitting true\n", :rij),
            (:water, "hf", "density_fitting true\nri_k true\n", :rijk),
            (:water, "hf", "ri_k true\n", :rik),
        )
        mktempdir() do dir
            inp_path, out = joinpath(dir, "m.inp"), joinpath(dir, "m.extxyz")
            write(inp_path, EvalStrict.input_text(mol, method, extra))
            res = gradient_from_input(inp_path; output = out)
            inp = QuantumEngine.Input.parse_input(inp_path).input
            m = QuantumEngine.Input.molecule(inp)
            aux = build_basis(m, "def2-universal-jkfit")
            path = jk === :rij ? RIJ(aux) : jk === :rijk ? RIJK(aux) : jk === :rik ? RIK(aux) : jk
            o = SCF._input_options(Float64, inp, 13, 1, 512_000_000, false)
            E, G = Evaluator(HartreeFock(path), "sto-3g"; scf_options = o)(m)
            @test EvalRef.same(G, res.total)
            energy, species, pos, frc = EvalRef.minimal_extxyz(out)
            @test EvalRef.same(energy, E * HARTREE_TO_EV)
            @test EvalRef.same(frc, (-G .* HARTREE_TO_EV) ./ BOHR_TO_ANGSTROM)
            @test species == [a.symbol for a in m.atoms]
            @test maximum(abs, sum(frc; dims = 2)) <= 1.0e-8
            @test size(res.total) == (3, length(m.atoms))
        end
    end
end

@testitem "evaluator: failed call keeps state" setup = [Fixtures, TwoElectron, HFGrad, EvalRef] begin
    using QuantumEngine: SCFNotConverged
    using QuantumEngine.SCF: HartreeFock, DirectJK
    using QuantumEngine.Gradients: Evaluator
    water = Fixtures.water()
    ev = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = EvalRef.tight())
    ev(water)
    symbols = copy(ev.symbols)
    strict = Evaluator(HartreeFock(DirectJK()), "6-31g"; scf_options = EvalRef.tight(max_iterations = 1))
    strict.guess1 = ev.guess1
    strict.symbols, strict.charge, strict.multiplicity = ev.symbols, ev.charge, ev.multiplicity
    @test_throws SCFNotConverged strict(HFGrad.moved(water, 1, 3, 1.0e-3))
    @test strict.symbols == symbols
    @test strict.guess1 === ev.guess1
    @test iszero(strict.iterations)
end

# A solvated run from an input builds the continuum around the builder of its method; the forces still sum to zero, and the solvent changes them.
@testitem "gradient from input: solvated" begin
    using QuantumEngine.Gradients: GradientResult, gradient_from_input
    body = "geometry angstrom\nH 0 0 0\nH 0 0 0.85\nend\nbasis sto-3g\nmethod hf\nscf_convergence 1e-10\n"
    mktempdir() do dir
        forces(extra) = (path = joinpath(dir, "h2.inp"); write(path, extra * body); gradient_from_input(path; output = joinpath(dir, "h2.extxyz")).total)
        gas = forces("")
        wet = forces("solvation pcm\npcm_switching iswig\n")
        @test wet isa Matrix{Float64}
        @test maximum(abs, sum(wet; dims = 2)) < 1.0e-8
        @test maximum(abs, wet - gas) > 1.0e-6
    end
end
