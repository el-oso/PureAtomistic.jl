# The evaluator of `Gradients` (energy and gradient of a Hartree-Fock method on a molecule, with the
# warm start between calls), the gradient of an input file with its extended XYZ output, and the
# methods whose gradient is not built.

@testmodule EvalRef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCFOptions, HartreeFock, DirectJK, PackedJK, RIJK
    using QuantumEngine.Gradients: Evaluator

    export tight, minimal_extxyz, input_text

    "An input file of a method on the molecule `mol` (`:water` or `:oh`) with the extra lines `extra`."
    function input_text(mol::Symbol, method, extra = "")
        geometry = mol === :water ? "O 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n" : "O 0.0 0.0 0.0\nH 0.0 0.0 0.96966\n"
        mult = mol === :water ? 1 : 2
        return "charge 0\nmultiplicity $mult\n\ngeometry angstrom\n$geometry" * "end\n\nbasis sto-3g\nmethod $method\nscf_convergence 1e-8\nmax_iterations 200\n$extra"
    end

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
        @test E == scf.energy
        @test G == res.total
        @test size(G) == (3, length(mol.atoms))
        @test ev.iterations == scf.iterations
    end
end

@testitem "evaluator: warm start" setup = [Fixtures, HFGrad, EvalRef] begin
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
        @test E == scf.energy
        @test G == res.total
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
    using QuantumEngine.SCF: SCF, HartreeFock, PackedJK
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
    method hf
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
        ev = Evaluator(HartreeFock(PackedJK()), "6-31g"; scf_options = o)
        E, G = ev(mol)
        @test G == res.total
        # The file holds the evaluator's values converted with `Units`, written and read back bit for bit.
        @test energy == E * HARTREE_TO_EV
        @test frc == (-G .* HARTREE_TO_EV) ./ BOHR_TO_ANGSTROM
        @test species == [a.symbol for a in mol.atoms]
        @test pos == reduce(hcat, [a.position .* BOHR_TO_ANGSTROM for a in mol.atoms])
        # The forces of a free molecule sum to zero.
        @test maximum(abs, sum(frc; dims = 2)) <= 1.0e-8
        # Inputs whose energy the gradient does not differentiate (Kohn-Sham, MP2, a field, restricted
        # open-shell) are refused before any SCF, and no file is written.
        rm(out)
        for refused in (
                replace(text, "method hf" => "method pbe"), replace(text, "method hf" => "method mp2"),
                text * "electric_field 0 0 0.01\n", replace(text, "method hf" => "method rohf"),
            )
            write(inp_path, refused)
            @test_throws NotImplemented gradient_from_input(inp_path; output = out)
            @test !isfile(out)
        end
    end
end

@testitem "gradient from input: unrestricted and density-fitted" setup = [Fixtures, EvalRef] begin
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
            write(inp_path, EvalRef.input_text(mol, method, extra))
            res = gradient_from_input(inp_path; output = out)
            inp = QuantumEngine.Input.parse_input(inp_path).input
            m = QuantumEngine.Input.molecule(inp)
            aux = build_basis(m, "def2-universal-jkfit")
            path = jk === :rij ? RIJ(aux) : jk === :rijk ? RIJK(aux) : jk === :rik ? RIK(aux) : jk
            o = SCF._input_options(Float64, inp, 13, 1, 512_000_000, false)
            E, G = Evaluator(HartreeFock(path), "sto-3g"; scf_options = o)(m)
            @test G == res.total
            energy, species, pos, frc = EvalRef.minimal_extxyz(out)
            @test energy == E * HARTREE_TO_EV
            @test frc == (-G .* HARTREE_TO_EV) ./ BOHR_TO_ANGSTROM
            @test species == [a.symbol for a in m.atoms]
            @test maximum(abs, sum(frc; dims = 2)) <= 1.0e-8
            @test size(res.total) == (3, length(m.atoms))
        end
    end
end

# One and two workers give one workspace type, with a pool only for two.
@testitem "exchange-correlation workspaces: one type for any worker count" setup = [Fixtures] begin
    using QuantumEngine.DFT: XCWorkspace, XCGradientWorkspace, resolve_functional, build_grid, grid_level_spec
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    spec = resolve_functional(Val(:pbe), Float64)
    grid = build_grid(water, bs, grid_level_spec(1))
    energy_ws(s, g, b, nw) = XCWorkspace{Float64}(s, g, b; nworkers = nw)
    gradient_ws(s, g, b, m, nw) = XCGradientWorkspace{Float64}(s, g, b, m; nworkers = nw)
    for (make, args) in ((energy_ws, (spec, grid, bs)), (gradient_ws, (spec, grid, bs, water)))
        serial, threaded = make(args..., 1), make(args..., 2)
        try
            @test typeof(serial) === typeof(threaded)
            @test isnothing(serial.pool) && !isnothing(threaded.pool)
        finally
            close(serial)
            close(threaded)
        end
    end
end

@testitem "evaluator: failed call keeps state" setup = [Fixtures, HFGrad, EvalRef] begin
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
