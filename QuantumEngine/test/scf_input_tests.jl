# The conversion of an input file into an SCF run: the options it maps, the reference and J/K path
# it chooses, the restart from a checkpoint and its lenient fallback, and the input options that
# are not built.

@testmodule InputRef begin
    using QuantumEngine
    using QuantumEngine.Input: InputFile
    using QuantumEngine.SCF: scf_from_input
    using QuantumEngine.IO: Logger, Normal
    using Test: Test

    export mk, run_input, section_of, expect_section

    "The input of `mol` with the keyword settings `kw`."
    mk(mol; kw...) = InputFile(; atoms = mol.atoms, charge = mol.charge, multiplicity = mol.multiplicity, kw...)

    """
        run_input(inp; kw...) -> (summary, result, log)

    The summary of `scf_from_input` on `inp` in its basis, the full result `f` received and the text
    logged at `Normal`.
    """
    function run_input(inp::InputFile; kw...)
        mol = molecule(inp)
        bs = build_basis(mol, inp.basis)
        io = IOBuffer()
        results = Any[]
        summary = scf_from_input(r -> (push!(results, r); nothing), inp, mol, bs, Logger(io, devnull; verbosity = Normal); kw...)
        return summary, only(results), String(take!(io))
    end

    "The section of the `NotImplemented` error that `f()` throws."
    function section_of(f)
        try
            f()
        catch e
            e isa NotImplemented && return e.section
            rethrow()
        end
        return nothing
    end

    "Tests that `f()` throws a `NotImplemented` error of `section`, by its field and by its message."
    function expect_section(f, section::String)
        Test.@test section_of(f) == section
        Test.@test_throws section f()
        return nothing
    end
end

@testitem "input: ecp" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: InputFile
    text(word) = "basis sto-3g\nmethod rhf\n$(word)\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n"
    for word in ("ecp def2", "ecp_name def2")
        inp = parse_inp(text(word)).input
        @test inp.use_ecp
        expect_section(() -> run_input(inp), "14-embedding §ECP")
    end
    inp = mk(Fixtures.h2(); use_ecp = true)
    @test_throws "effective core potential" run_input(inp)
end

@testitem "input: solvation" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: SolvationSpec, PCM, SMD, SMDSurface, WATER
    using QuantumEngine.Solvation: smd_surface_term, surface_areas, _smd_radii, _smd_atoms, _smd_parameters, _surface_tensions
    using QuantumEngine.Units: ANGSTROM_TO_BOHR, HARTREE_TO_KCAL
    h2 = Fixtures.h2()
    input(; kw...) = mk(h2; basis = "sto-3g", scf_convergence = 1.0e-10, solvation = SolvationSpec(; kw...))
    s, _, log = run_input(input(; model = SMD))
    electrostatic, _, _ = run_input(input(; model = PCM, epsilon = WATER.epsilon, surface = SMDSurface))
    term = smd_surface_term(h2, WATER)
    @test s.energy - electrostatic.energy ≈ term.energy atol = 1.0e-10
    # The parameter of H in water (J. Phys. Chem. B 113, 6378 (2009), Table 4), 48.69 cal mol⁻¹ Å⁻².
    area = sum(surface_areas(h2, fill(1.6 * ANGSTROM_TO_BOHR, 2), 770; switching = :iswig))
    @test term.energy * HARTREE_TO_KCAL ≈ 0.04869 * area
    @test _surface_tensions(_smd_atoms(h2), _smd_parameters(WATER)) ≈ [48.69, 48.69]
    @test _smd_radii(h2, WATER.alpha) ≈ fill(1.2 * ANGSTROM_TO_BOHR, 2) # Table 3
    @test occursin("SMD Solvation Model Results (Solvent: water)\n", log)
end

@testitem "input: dispersion" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: D3
    @test_throws "dispersion: no D3(BJ) parameters are known for the method lda" run_input(mk(Fixtures.h2(); method = QuantumEngine.Input.MethodSpec(QuantumEngine.Input.LDA, QuantumEngine.Input.AutoReference, (0, 0), 0.0), dispersion = true))
    expect_section(() -> run_input(mk(Fixtures.h2(); vdw_kernel = D3)), "14-embedding §dispersion")
end

@testitem "input: dmft" setup = [Fixtures, InputRef] begin
    expect_section(() -> run_input(mk(Fixtures.h2(); use_dmft = true)), "25 DMFT and IQA")
end

@testitem "input: admm" setup = [Fixtures, InputRef] begin
    expect_section(() -> run_input(mk(Fixtures.h2(); admm = true)), "04-scf §ADMM")
end

@testitem "input: ediis" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: EDIIS
    expect_section(() -> run_input(mk(Fixtures.h2(); diis_method = EDIIS)), "04-scf §EDIIS")
end

@testitem "input: compute mode" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: BSSE, GPU, Hybrid
    using QuantumEngine.Gradients: gradient_from_input
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Embedding: bsse_from_input
    using QuantumEngine.SCF: HartreeFock, OnDevice, PackedJK, RestrictedReference, run_scf
    for (mode, word) in ((GPU, "gpu"), (Hybrid, "hybrid"))
        inp = mk(Fixtures.h2(); compute_mode = mode)
        @test_throws "scf: compute_mode $word needs a backend: load AMDGPU, CUDA or Metal and pass its backend, such as backend = ROCBackend()" run_input(inp)
        # The runs that take no backend refuse the mode.
        for run in (() -> gradient_from_input(inp, "h2.inp"; output = "h2.extxyz"), () -> optimize_from_input(inp, "h2.inp"))
            @test_throws "scf: compute_mode $word is supported for a single-point energy only; from Julia, run_scf with OnDevice(method, backend)" run()
        end
    end
    pair = mk(Molecule([Fixtures.h2().atoms; [Atom("H", a.position .+ [5.0, 0.0, 0.0]) for a in Fixtures.h2().atoms]]); compute_mode = GPU, run_mode = BSSE, fragments = [[1, 2], [3, 4]])
    @test_throws "scf: compute_mode gpu is supported for a single-point energy only" bsse_from_input(pair, "h2.inp")
    @test_throws "scf: a backend is given, but the input has compute_mode cpu; set compute_mode gpu or hybrid" run_input(mk(Fixtures.h2()); backend = "x")
    # A value that is no backend.
    h2 = Fixtures.h2()
    @test_throws "scf: a device has nothing to do" run_scf(RestrictedReference(), h2, build_basis(h2, "sto-3g"), OnDevice(HartreeFock(PackedJK()), "x"))
end

@testitem "input: lattice" setup = [Fixtures, InputRef] begin
    using StaticArrays: SMatrix
    lattice = SMatrix{3, 3, Float64, 9}(10, 0, 0, 0, 10, 0, 0, 0, 10)
    expect_section(() -> run_input(mk(Fixtures.h2(); lattice)), "15-planewaves")
end

# The unbuilt-option checks run before any integral is computed: a run that throws logs nothing.
@testitem "input: unbuilt options throw before the run" setup = [Fixtures, InputRef, HostDevices] begin
    using QuantumEngine.SCF: HartreeFock, OnDevice, PackedJK, WithField
    using StaticArrays: SVector
    io = IOBuffer()
    inp = mk(Fixtures.h2(); admm = true)
    mol = molecule(inp)
    @test_throws NotImplemented QuantumEngine.SCF.scf_from_input(
        r -> nothing, inp, mol, build_basis(mol, inp.basis), QuantumEngine.IO.Logger(io, devnull)
    )
    @test isempty(take!(io))
    # A compute mode without its backend, and a backend without its mode.
    using QuantumEngine.Input: GPU, Hybrid
    @test_throws "scf: compute_mode gpu needs a backend: load AMDGPU, CUDA or Metal" run_input(mk(Fixtures.h2(); compute_mode = GPU))
    @test_throws "scf: compute_mode hybrid is supported for a single-point energy only" QuantumEngine.SCF._check_input_built(mk(Fixtures.h2(); compute_mode = Hybrid))
    @test_throws "scf: a backend is given, but the input has compute_mode cpu" run_input(mk(Fixtures.h2()); backend = "x")
    # With a backend the same mode runs, and the log names the device.
    fitted(; kw...) = mk(Fixtures.h2(); basis = "sto-3g", scf_convergence = 1.0e-10, use_ri_j = true, use_ri_k = true, kw...)
    dev, _, text = run_input(fitted(; compute_mode = GPU); backend = HostBackend())
    @test abs(dev.energy - first(run_input(fitted())).energy) <= 2.0e-10
    @test occursin("scf: on the device: J, K\n", text)
    # A value that is no backend, and a method that is no innermost one.
    @test_throws "integrals: a device needs a KernelAbstractions backend" run_input(fitted(; compute_mode = GPU); backend = "x")
    field = WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 0.1))
    @test_throws "goes inside every other decorator, as in WithField(OnDevice(method, backend), field); got WithField" OnDevice(field, HostBackend())
end

@testitem "input: options" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: _input_options
    using QuantumEngine.Units: BOLTZMANN_K, HARTREE_TO_JOULE
    inp = mk(
        Fixtures.h2(); scf_convergence = 1.0e-9, max_iterations = 17, conv_tol_density = 3.0e-7,
        diis_reset_threshold = 0.004, damping = 0.3, level_shift = 0.2, auto_stabilize = false,
        robust_convergence = true, smearing = 1000.0,
    )
    o = _input_options(Float64, inp, 2, 3, 12345, true)
    @test o.energy_tol == 1.0e-9
    @test o.density_tol == 3.0e-7
    @test o.commutator_tol == min(100 * 1.0e-9, 1.0e-5)
    @test o.max_iterations == 17
    @test o.diis_reset_threshold == 0.004
    @test o.damping == 0.3
    @test o.level_shift == 0.2
    @test !o.auto_stabilize
    @test o.robust
    @test o.diis === :cdiis
    @test o.smearing === :fermi_dirac
    @test o.smearing_width == BOLTZMANN_K / HARTREE_TO_JOULE * 1000.0
    @test (o.nworkers, o.memory_limit_bytes, o.lenient) == (3, 12345, true)
    # Without a damping, smearing or density threshold in the input the options keep their defaults.
    d = _input_options(Float64, mk(Fixtures.h2(); damping = 0.0), 2, 1, 10^8, false)
    @test d.damping == 0
    @test d.smearing === :none && d.smearing_width == 0
    @test d.density_tol == 1.0e-5 && d.energy_tol == 1.0e-6
    @test d.diis_reset_threshold == 0.1
    # A damping at or below the oracle's floor does not damp.
    @test _input_options(Float64, mk(Fixtures.h2(); damping = 1.0e-11), 2, 1, 10^8, false).damping == 0
    # Another type takes 100 and 10 times the energy threshold, capped at the larger of 1e-5 and
    # the multiple of the type's floors.
    o32 = _input_options(Float32, mk(Fixtures.h2(); scf_convergence = 1.0e-3), 2, 1, 10^8, false)
    @test o32 isa QuantumEngine.SCF.SCFOptions{Float32}
    @test (o32.energy_tol, o32.commutator_tol, o32.density_tol) == (1.0f-3, 1.0f-5, 1.0f-5)
    o32d = _input_options(Float32, mk(Fixtures.h2(); scf_convergence = 1.0e-3, conv_tol_density = 2.0e-4), 2, 1, 10^8, false)
    @test o32d.density_tol == 2.0f-4
end

@testitem "input: diis_reset_threshold" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: _input_options
    for x in (1.0e-3, 0.05, 0.1)
        @test _input_options(Float64, mk(Fixtures.h2(); diis_reset_threshold = x), 2, 1, 10^8, false).diis_reset_threshold == x
    end
end

@testitem "input: conv_tol_density" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, PackedJK
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    explicit(tol) = run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); options = SCFOptions(density_tol = tol))
    base = mk(water; basis = "sto-3g")
    tight = mk(water; basis = "sto-3g", conv_tol_density = 1.0e-9)
    s0, _, _ = run_input(base)
    s1, _, _ = run_input(tight)
    e0, e1 = explicit(1.0e-5), explicit(1.0e-9)
    @test (s0.iterations, s0.energy) == (e0.iterations, e0.energy)
    @test (s1.iterations, s1.energy) == (e1.iterations, e1.energy)
    @test s1.iterations > s0.iterations
end

@testitem "input: smearing" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.Units: BOLTZMANN_K, HARTREE_TO_JOULE
    h2 = Molecule([Atom("H", [0.0, 0.0, -2.0]), Atom("H", [0.0, 0.0, 2.0])])
    bs = build_basis(h2, "sto-3g")
    for T in (1000.0, 40000.0)
        width = BOLTZMANN_K / HARTREE_TO_JOULE * T
        r = run_scf(
            RestrictedReference(), h2, bs, HartreeFock(PackedJK());
            options = SCFOptions(smearing = :fermi_dirac, smearing_width = width)
        )
        s, result, _ = run_input(mk(h2; basis = "sto-3g", smearing = T))
        @test s.energy == r.energy && s.iterations == r.iterations
        @test result.occupations == r.occupations
    end
    # At 40000 K the second orbital is partly occupied.
    _, hot, _ = run_input(mk(h2; basis = "sto-3g", smearing = 40000.0))
    @test 1.0e-6 < hot.occupations[1][2] < 2
end

@testitem "input: reference" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: Restricted, Unrestricted, RestrictedOpen, AutoReference, MethodSpec, HF
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, RestrictedOpenReference
    spec(ref) = MethodSpec(HF, ref, (0, 0), 0.0)
    water, o2 = Fixtures.water(), Fixtures.o2_triplet()
    kw = (; basis = "sto-3g", scf_convergence = 1.0e-10)

    s, r, _ = run_input(mk(water; kw...))
    @test r.reference isa RestrictedReference
    @test (s.nspin, s.n_alpha, s.n_beta) == (1, 5, 5)
    e_restricted = s.energy

    s, r, _ = run_input(mk(water; kw..., method = spec(Unrestricted)))
    @test r.reference isa UnrestrictedReference
    @test (s.nspin, s.n_alpha, s.n_beta) == (2, 5, 5)
    @test abs(s.energy - e_restricted) <= 1.0e-8

    s, r, _ = run_input(mk(water; kw..., method = spec(Restricted)))
    @test r.reference isa RestrictedReference && s.nspin == 1

    s, r, _ = run_input(mk(o2; kw...))
    @test r.reference isa UnrestrictedReference
    @test (s.nspin, s.n_alpha, s.n_beta) == (2, 9, 7)
    e_auto = s.energy

    # `method rohf`: one set of orbitals.
    parsed = parse_inp("basis sto-3g\nmethod rohf\nmultiplicity 3\nscf_convergence 1e-10\ngeometry angstrom\nO 0 0 0\nO 1.208 0 0\nend\n")
    @test parsed.input.method.reference == RestrictedOpen
    s, r, _ = run_input(parsed.input)
    @test r.reference isa RestrictedOpenReference
    @test (s.nspin, s.n_alpha, s.n_beta) == (2, 9, 7)

    # `rhf` on an open shell: the input layer warns and asks for the automatic reference.
    text = "basis sto-3g\nmethod rhf\nmultiplicity 3\nscf_convergence 1e-10\ngeometry angstrom\nO 0 0 0\nO 1.208 0 0\nend\n"
    parsed = parse_inp(text; lenient = true)
    @test !isempty(parsed.warnings)
    @test parsed.input.method.reference == AutoReference
    s, r, _ = run_input(parsed.input)
    @test r.reference isa UnrestrictedReference
    @test (s.nspin, s.n_alpha, s.n_beta) == (2, 9, 7)
    @test s.energy == e_auto
end

@testitem "input: J/K path" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Integrals: _packed_eri_bytes
    water = Fixtures.water()
    inp = mk(water; basis = "6-31g", scf_convergence = 1.0e-10)
    bs = build_basis(water, "6-31g")
    need = Int(_packed_eri_bytes(Float64, bs.nao))
    # The packed store fits at exactly its size at one worker; "input: J/K path workers" checks two.
    sp, _, log = run_input(inp; memory_limit_bytes = need)
    @test occursin("scf: J/K path PackedJK\n", log)
    @test !occursin("DirectJK", log)
    @test sp.n_alpha == 5
    # One byte less selects the integral-direct path.
    sd, _, log = run_input(inp; memory_limit_bytes = need - 1)
    @test occursin("scf: J/K path DirectJK", log)
    @test !occursin("PackedJK", log)
    @test abs(sd.energy - sp.energy) <= 1.0e-9
end

# Two workers on the input path, in the merged child of `ThreadSections` (`test/threads/input_jk_child.jl`).
@testitem "input: J/K path workers" setup = [ThreadSections] begin
    @test ThreadSections.passed("input J/K workers")
end

@testitem "input: ri_k only" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, RIK, PackedJK
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    aux = build_basis(water, "def2-universal-jkfit")
    options = SCFOptions(energy_tol = 1.0e-10)
    s, _, log = run_input(mk(water; basis = "sto-3g", scf_convergence = 1.0e-10, use_ri_k = true))
    @test occursin("scf: J/K path RIK", log)
    ref = run_scf(RestrictedReference(), water, bs, HartreeFock(RIK(aux)); options)
    @test s.energy == ref.energy && s.iterations == ref.iterations
    exact = run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); options)
    @test s.energy != exact.energy
    @test abs(s.energy - exact.energy) < 1.0e-3
end

@testitem "input: ri_j and ri_j with ri_k" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: run_scf, SCFOptions, RestrictedReference, HartreeFock, RIJ, RIJK
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    aux = build_basis(water, "def2-universal-jkfit")
    options = SCFOptions(energy_tol = 1.0e-10)
    for (kw, name, path) in (((; use_ri_j = true), "RIJ", RIJ(aux)), ((; use_ri_j = true, use_ri_k = true), "RIJK", RIJK(aux)))
        s, _, log = run_input(mk(water; basis = "sto-3g", scf_convergence = 1.0e-10, kw...))
        @test occursin("scf: J/K path $(name)\n", log)
        ref = run_scf(RestrictedReference(), water, bs, HartreeFock(path); options)
        @test s.energy == ref.energy && s.iterations == ref.iterations
    end
end

@testitem "input: aux default" setup = [Fixtures, InputRef] begin
    h2 = Fixtures.h2()
    _, _, log = run_input(mk(h2; use_ri_j = true))
    @test occursin("scf: aux_basis is not given; using def2-universal-jkfit", log)
    @test occursin("basis def2-universal-jkfit:", log)
    # A named auxiliary basis logs no note.
    _, _, named = run_input(mk(h2; use_ri_j = true, aux_basis = "def2-universal-jkfit"))
    @test !occursin("aux_basis is not given", named)
    @test occursin("basis def2-universal-jkfit:", named)
    # No density fitting, no auxiliary basis.
    _, _, plain = run_input(mk(h2))
    @test !occursin("aux_basis", plain) && !occursin("jkfit", plain)
end

@testitem "input: summary" setup = [Fixtures, InputRef] begin
    s, r, _ = run_input(mk(Fixtures.water(); basis = "sto-3g"))
    @test s isa QuantumEngine.SCF.SCFSummary{Float64}
    @test s.energy == r.energy && s.iterations == r.iterations
    @test (s.n_alpha, s.n_beta) == (r.n_alpha, r.n_beta)
end

@testitem "input: Float32" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: scf_from_input
    using QuantumEngine.IO: Logger
    inp = mk(Fixtures.h2(); basis = "sto-3g", scf_convergence = 1.0e-3)
    mol = molecule(inp)
    got = Any[]
    s = scf_from_input(r -> (push!(got, r); nothing), inp, mol, build_basis(mol, "sto-3g", Float32), Logger(devnull, devnull))
    @test s isa QuantumEngine.SCF.SCFSummary{Float32}
    @test only(got).energy isa Float32
    # The run stops with the commutator below the threshold the conversion sets.
    @test only(got).history[end].commutator < 1.0f-5
    @test only(got).history[end].dP < 1.0f-5
    s64, _, _ = run_input(mk(Fixtures.h2(); basis = "sto-3g", scf_convergence = 1.0e-10))
    @test abs(Float64(s.energy) - s64.energy) <= 1.0e-5
end

@testitem "input: inferred" setup = [Fixtures, InputRef] begin
    using StaticArrays: SVector
    using QuantumEngine.SCF: scf_from_input, SCFSummary
    using QuantumEngine.IO: Logger
    inp = mk(Fixtures.h2(); basis = "sto-3g")
    mol = molecule(inp)
    bs = build_basis(mol, "sto-3g")
    lg = Logger(devnull, devnull)
    drop(r) = nothing
    @test (@inferred scf_from_input(drop, inp, mol, bs, lg)) isa SCFSummary{Float64}
    @test (@inferred scf_from_input(drop, inp, mol, bs, lg; nworkers = 1, memory_limit_bytes = 10^8, lenient = true)) isa SCFSummary{Float64}
    @test_throws TypeError scf_from_input(r -> 1, inp, mol, bs, lg)
    finp = mk(Fixtures.h2(); basis = "sto-3g", electric_field = SVector(0.0, 0.0, 0.01))
    @test (@inferred scf_from_input(drop, finp, mol, bs, lg)) isa SCFSummary{Float64}
end

@testitem "input: lenient restart fallback" setup = [Fixtures, InputRef] begin
    using QuantumEngine.SCF: write_checkpoint, run_scf, SCFOptions, RestrictedReference, HartreeFock, PackedJK
    h2 = Fixtures.h2()
    path = tempname()
    try
        small = build_basis(h2, "sto-3g")
        write_checkpoint(path, run_scf(RestrictedReference(), h2, small, HartreeFock(PackedJK())), h2, small)

        # Another basis: an error naming the mismatch, or a warning and the default guess.
        other = mk(h2; basis = "6-31g", checkpoint = path, load_checkpoint = true)
        @test_throws "checkpoint field basis name is sto-3g, the basis is 6-31g" run_input(other)
        s, _, log = run_input(other; lenient = true)
        @test occursin("Warning: scf: checkpoint $(path) is not used: scf: checkpoint field basis name is sto-3g", log)
        @test occursin("starting from the default guess", log)
        fresh, _, _ = run_input(mk(h2; basis = "6-31g"))
        @test s.energy == fresh.energy && s.iterations == fresh.iterations

        # A file that is not there, or that is not a checkpoint, throws whether or not `lenient`.
        missing_file = mk(h2; basis = "sto-3g", checkpoint = path * ".none", load_checkpoint = true)
        @test_throws SystemError run_input(missing_file)
        @test_throws SystemError run_input(missing_file; lenient = true)
        write(path * ".bad", "not a checkpoint file")
        bad = mk(h2; basis = "sto-3g", checkpoint = path * ".bad", load_checkpoint = true)
        @test_throws InputError run_input(bad)
        @test_throws InputError run_input(bad; lenient = true)
        rm(path * ".bad")
    finally
        rm(path; force = true)
    end
end

@testitem "input: checkpoint restart" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, HF, Unrestricted
    using QuantumEngine.SCF: write_checkpoint, run_scf, SCFOptions, UnrestrictedReference, RestrictedReference,
        HartreeFock, PackedJK
    path = tempname()
    try
        # A compatible checkpoint starts the run from its density: fewer iterations than the default guess.
        water = Fixtures.water()
        bs = build_basis(water, "sto-3g")
        options = SCFOptions(energy_tol = 1.0e-10)
        write_checkpoint(path, run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); options), water, bs)
        base = mk(water; basis = "sto-3g", scf_convergence = 1.0e-10)
        cold, _, _ = run_input(base)
        warm, _, log = run_input(mk(water; basis = "sto-3g", scf_convergence = 1.0e-10, checkpoint = path, load_checkpoint = true))
        @test !occursin("not used", log)
        @test warm.iterations < cold.iterations
        @test abs(warm.energy - cold.energy) <= 1.0e-9

        # A checkpoint of the other spin treatment is a read error: it names the field whether or not `lenient`.
        unrestricted = mk(water; basis = "sto-3g", method = MethodSpec(HF, Unrestricted, (0, 0), 0.0), checkpoint = path, load_checkpoint = true)
        @test_throws "checkpoint field is_unrestricted is 0" run_input(unrestricted)
        @test_throws "checkpoint field is_unrestricted is 0" run_input(unrestricted; lenient = true)

        # The same restart for an unrestricted reference.
        o2 = Fixtures.o2_triplet()
        obs = build_basis(o2, "sto-3g")
        write_checkpoint(path, run_scf(UnrestrictedReference(), o2, obs, HartreeFock(PackedJK()); options), o2, obs)
        ucold, _, _ = run_input(mk(o2; basis = "sto-3g", scf_convergence = 1.0e-10))
        uwarm, _, _ = run_input(mk(o2; basis = "sto-3g", scf_convergence = 1.0e-10, checkpoint = path, load_checkpoint = true))
        @test uwarm.iterations < ucold.iterations

        # A restart that names no file.
        @test_throws "scf: load_checkpoint is set but the input names no checkpoint" run_input(
            mk(water; basis = "sto-3g", load_checkpoint = true)
        )
    finally
        rm(path; force = true)
    end
end

@testitem "input: restart with an inconsistent checkpoint" setup = [Fixtures, InputRef, CkptRef] begin
    using QuantumEngine.SCF: write_checkpoint, run_scf, RestrictedReference, HartreeFock, PackedJK
    using QuantumEngine.IO: QChkDataset, read_qchk, write_qchk
    water = Fixtures.water()
    bs = build_basis(water, "sto-3g")
    path = tempname()
    try
        write_checkpoint(path, run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK())), water, bs)
        # Orbital coefficients of another size than the density: a read error, also under `lenient`.
        write_qchk(path, CkptRef.with_entry(read_qchk(path), "scf", "mo_coefficients", QChkDataset(zeros(2, 2))))
        inp = mk(water; basis = "sto-3g", checkpoint = path, load_checkpoint = true)
        @test_throws DimensionMismatch run_input(inp)
        @test_throws DimensionMismatch run_input(inp; lenient = true)
    finally
        rm(path; force = true)
    end
end

@testitem "input: unbuilt F12, ZORA and ONIOM" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: ONIOMSpec, MethodSpec, HF, AutoReference
    h2 = Fixtures.h2()
    expect_section(() -> run_input(mk(h2; use_f12 = true)), "22 coupled-cluster extensions")
    expect_section(() -> run_input(mk(h2; zora = true)), "99-open-questions §Q-SCOPE")
    spec = MethodSpec(HF, AutoReference, (0, 0), 0.0)
    expect_section(() -> run_input(mk(h2; oniom = ONIOMSpec(spec, spec, [1], nothing, nothing))), "14-embedding §ONIOM")
end

# Every field of `InputFile` is read by the conversion, left to the driver, rejected as unbuilt, or refused by `check_unused` when it is set.
# A new field is in none and fails here.
@testitem "input: every InputFile field is classified" begin
    using QuantumEngine.Input: InputFile
    read_fields = (
        :atoms, :point_charges, :charge, :multiplicity, :basis, :method, :scf_convergence, :max_iterations,
        :conv_tol_density, :diis_reset_threshold, :damping, :smearing, :level_shift, :auto_stabilize,
        :robust_convergence, :use_ri_j, :use_ri_k, :aux_basis, :checkpoint, :load_checkpoint, :electric_field, :hubbard, :hubbard_projection, :solvation, :grid_level,
        :guess, :guess_charges, :guess_spins, :dispersion, :vdw_kernel,
    )
    thrown_fields = (
        :diis_method, :compute_mode,
        :admm, :admm_basis, :use_ecp, :ecp_name, :use_dmft, :dmft_temperature, :dmft_n_freq, :dmft_n_bath,
        :dmft_u, :dmft_j, :lattice,
        :use_f12, :f12_gamma, :f12_model, :oniom, :zora,
    )
    driver_fields = (
        :product_atoms, :title, :run_mode, :neb_k, :neb_images,
        :climbing_image, :temperature, :pressure, :symmetry_number, :output, :verbosity, :export_molden,
        :export_cube, :population, :constraints, :irc_step_size, :irc_max_points, :irc_direction,
        :tddft_states, :tddft_method, :compute_soc, :tddft_triplets, :fragments, :fragment_charges, :fragment_multiplicities, :md, :bader_method,
    )
    refused_fields = (:export_wfx, :nbo, :ts_target_mode, :ts_trust_radius, :kpoints, :kpath, :dos_k_grid, :dos_sigma, :pw_cutoff, :pbc)
    sets = (read_fields, thrown_fields, driver_fields, refused_fields)
    all_fields = Tuple(fieldnames(InputFile))
    @test isempty(setdiff(all_fields, Iterators.flatten(sets)))
    @test isempty(setdiff(Iterators.flatten(sets), all_fields))
    @test length(unique(collect(Iterators.flatten(sets)))) == sum(length, sets)
end

@testmodule FieldRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions, WithField
    using StaticArrays: SVector

    export OPTIONS, field_run, FIELD_Z

    "The options of the converged runs."
    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    "The field of the oracle's capture: 0.01 au along z."
    const FIELD_Z = SVector(0.0, 0.0, 0.01)

    """
        field_run(ref, mol, basis, field; options = OPTIONS, kw...) -> SCFResult

    The Hartree–Fock run of `mol` in `basis` on `DirectJK` in the uniform field `field`.
    """
    field_run(ref, mol, basis::AbstractString, field; options = OPTIONS, kw...) =
        run_scf(ref, mol, build_basis(mol, basis), WithField(HartreeFock(DirectJK()), field); options, kw...)
end

# The oracle leaves out the energy −f·Σ_A Z_A R_A of the nuclei in the field, which is taken from the run's energy; it is
# zero at this geometry and origin, and the items "field: total dipole" and "field: translation" check it.
# Class (a): the HF parity tolerance, `tolerance(case, "total_energy")` (hf.energy, 1e-9 Ha).
# Measured, run minus the term minus capture: −7.7e-13 Ha (19 iterations).
@testitem "field: oracle parity" setup = [Fixtures, FieldRef, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference
    case = "water_rhf_631g_field_1e10"
    mol = Fixtures.water()
    r = field_run(RestrictedReference(), mol, "6-31g", FIELD_Z)
    nuclear = -sum(a.Z * sum(FIELD_Z .* a.position) for a in mol.atoms)
    d = r.energy - nuclear - OracleHarness.reference(case, "total_energy")
    println("field: $(r.iterations) iterations, E − nuclear term − capture = $(d), nuclear term $(nuclear)")
    @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    @test r.energy_components.field != 0
end

# The derivative of the energy with respect to the field is −μ (Hellmann–Feynman), μ the dipole moment of
# the electrons and the nuclei. Class (c): the central difference has truncation error f² E‴/6 and the
# converged energies carry the 1e-10 stopping error, which the difference divides by 2f. Water along z:
# measured −2.40e-8, which scales as f² (−5.3e-9, −2.40e-8 and −9.7e-8 at f = 5e-5, 1e-4 and 2e-4), so it is
# the truncation, bounded by 4e-8. OH along a general direction: 1e-6 from the stopping error of the two energies
# plus 2e-7, ten times water's truncation; measured 4.0e-9. The runs of OH start from the density without the field: the hole of the
# ²Π state keeps its orientation. The derivative runs through the converged SCF, where automatic
# differentiation does not reach: a finite difference.
@testitem "field: total dipole" setup = [Fixtures, FieldRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, run_scf, HartreeFock, DirectJK, DensityGuess, dipole_moment
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector
    f = 1.0e-4
    for (ref, mol, basis, u, tol) in (
            (RestrictedReference(), Fixtures.water(), "6-31g", SVector(0.0, 0.0, 1.0), 4.0e-8),
            (UnrestrictedReference(), Fixtures.oh_radical(), "sto-3g", SVector(2.0, -1.0, 2.0) / 3, 1.2e-6),
        )
        bs = build_basis(mol, basis)
        r0 = run_scf(ref, mol, bs, HartreeFock(DirectJK()); options = OPTIONS)
        μ = sum(u .* dipole_moment(r0, dipole(bs), mol))
        guess = DensityGuess(r0.density, r0.mo_coefficients, r0.occupations)
        E(s) = field_run(ref, mol, basis, s * f * u; guess).energy
        fd = (E(1) - E(-1)) / 2f
        println("field: total dipole, $(basis), (E(+f) − E(−f))/2f = $(fd), −μ = $(-μ), sum = $(fd + μ)")
        @test abs(μ) > 0.1
        @test abs(fd + μ) <= tol
    end
end

# A shift d of the whole molecule changes the energy in a field f by −Q f·d for the net charge Q: nothing for water
# and f·d for OH⁻. The bound is the stopping error of two runs, each converged to 1e-10 Ha; measured 4.3e-14 Ha (water) and
# 5.0e-14 Ha (OH⁻), as the runs take the same iterations.
@testitem "field: translation" tags = [:checks] setup = [Fixtures, FieldRef] begin
    using QuantumEngine.SCF: RestrictedReference
    using StaticArrays: SVector
    f, d = SVector(0.003, -0.002, 0.01), SVector(1.5, -0.7, 2.0)
    shifted(m) = Molecule([Atom(a.symbol, a.position + d) for a in m.atoms]; charge = m.charge, multiplicity = m.multiplicity)
    hydroxide = Molecule(Fixtures.oh_radical().atoms; charge = -1)
    for (mol, change) in ((Fixtures.water(), 0.0), (hydroxide, sum(f .* d)))
        E(m) = field_run(RestrictedReference(), m, "6-31g", f).energy
        δ = E(shifted(mol)) - E(mol)
        println("field: translation, charge $(mol.charge), change $(δ), expected $(change), difference $(δ - change)")
        @test abs(δ - change) <= 2.0e-10
    end
end

# Closed-shell water: the unrestricted run with the field is the restricted run, class (c) 1e-8 Ha
# (both at 1e-10; the oracle has no UHF field). Measured: -4.3e-14 Ha.
@testitem "field: unrestricted" setup = [Fixtures, FieldRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    mol = Fixtures.water()
    ru = field_run(UnrestrictedReference(), mol, "6-31g", FIELD_Z)
    rr = field_run(RestrictedReference(), mol, "6-31g", FIELD_Z)
    println("field: unrestricted − restricted = $(ru.energy - rr.energy)")
    @test abs(ru.energy - rr.energy) <= 1.0e-8
    @test ru.energy_components.field ≈ rr.energy_components.field atol = 1.0e-8
end

# The input's field is the run of `WithField` in that field, for every J/K path and both
# references; a zero field is the field-free run.
@testitem "field: input stage" setup = [Fixtures, InputRef, FieldRef] begin
    using QuantumEngine.SCF: run_scf, HartreeFock, RIJK, PackedJK, WithField, SCFOptions, RestrictedReference, UnrestrictedReference
    using QuantumEngine.Input: MethodSpec, HF, Unrestricted
    using StaticArrays: SVector
    water = Fixtures.water()
    inp = mk(water; basis = "6-31g", scf_convergence = 1.0e-10, electric_field = FIELD_Z)
    s, r, log = run_input(inp)
    # The water store fits `memory_limit_bytes`, so the input runs on `PackedJK`.
    direct = run_scf(
        RestrictedReference(), water, build_basis(water, "6-31g"), WithField(HartreeFock(PackedJK()), FIELD_Z); options = SCFOptions(energy_tol = 1.0e-10),
    )
    println("field: input stage energy − direct run = $(s.energy - direct.energy)")
    @test s.energy == direct.energy
    @test r.energy_components.field == direct.energy_components.field
    @test occursin("scf: uniform electric field (0.0, 0.0, 0.01) au", log)
    # The field-free input logs no field line, and a zero field is the field-free energy.
    s0, _, log0 = run_input(mk(water; basis = "6-31g", scf_convergence = 1.0e-10))
    @test !occursin("electric field", log0)
    sz, rz, _ = run_input(mk(water; basis = "6-31g", scf_convergence = 1.0e-10, electric_field = SVector(0.0, 0.0, 0.0)))
    @test sz.energy == s0.energy
    @test rz.energy_components.field == 0
    # Both spins, and a density-fitted path (`WithField` around an `RIJK` builder).
    uspec = MethodSpec(HF, Unrestricted, (0, 0), 0.0)
    su, ru, _ = run_input(mk(water; basis = "6-31g", scf_convergence = 1.0e-10, electric_field = FIELD_Z, method = uspec))
    @test abs(su.energy - s.energy) <= 1.0e-8
    @test length(ru.density) == 2
    rinp = mk(water; basis = "6-31g", scf_convergence = 1.0e-10, electric_field = FIELD_Z, use_ri_j = true, use_ri_k = true)
    sr, _, rlog = run_input(rinp)
    bs = build_basis(water, "6-31g")
    aux = build_basis(water, "def2-universal-jkfit")
    rdirect = run_scf(RestrictedReference(), water, bs, WithField(HartreeFock(RIJK(aux)), FIELD_Z); options = SCFOptions(energy_tol = 1.0e-10))
    @test sr.energy == rdirect.energy
    @test occursin("scf: uniform electric field", rlog)
    # The energy of an ion in a field depends on the origin, which the log says.
    note = "its energy in the field depends on the origin of the coordinates"
    @test !occursin(note, log)
    _, _, ilog = run_input(mk(Fixtures.h3o_plus(); basis = "sto-3g", electric_field = FIELD_Z))
    @test occursin("scf: the molecule has charge 1; " * note, ilog)
    # The RI energy in the field differs from the exact one by the fitting error, not by the field.
    @test abs(sr.energy - s.energy) < 1.0e-3
end

# The builder adds Σ_k f_k D_k to F and reports Σ_k f_k tr(P D_k), on the densities the inner builder
# converted, and the energy of the nuclei, once for one and two densities; the other terms are the inner
# builder's. Class (b): the added term is a sum of three products with one rounding each, 4 eps |F| per
# entry after the addition; the energy is a sum of n² products per axis, n² eps Σ|P D_k f_k|, and of
# three products per atom, 9 eps Σ|f_k Z R_k| for water.
@testitem "field: builder" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, PackedJK, RestrictedReference, UnrestrictedReference, WithField,
        FieldBuilder, HFBuilder, fock_builder, fock!, exact_exchange, on_iteration!
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector
    using Random: MersenneTwister
    using LinearAlgebra: Symmetric
    # `Σ_A Z_A R_A` of the fixture is zero; the shift makes the energy of the nuclei nonzero.
    bs, mol, S, H = water_setup(Molecule([Atom(a.symbol, a.position .+ [0.3, -0.8, 1.1]) for a in Fixtures.water().atoms]))
    n = bs.nao
    D = dipole(bs)
    f = SVector(0.003, -0.002, 0.01)
    rng = MersenneTwister(7)
    sym() = (A = rand(rng, n, n); (A + A') / 20)
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    for path in (DirectJK(), PackedJK()), N in (1, 2)
        ref = N == 1 ? RestrictedReference() : UnrestrictedReference()
        inner = fock_builder(HartreeFock(path), ref, bs, mol, S, H; kw...)
        b = fock_builder(WithField(HartreeFock(path), f), ref, bs, mol, S, H; kw...)
        @test b isa FieldBuilder{Float64}
        @test b.inner isa HFBuilder
        @test exact_exchange(b) === 1.0
        @test on_iteration!(b, nothing, nothing, 1) === nothing
        Ps = ntuple(_ -> sym(), N)
        C, occ = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n), N)
        F0, F1 = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n, n), N)
        e0 = fock!(F0, inner, Ps, C, occ)
        e1 = fock!(F1, b, Ps, C, occ)
        for σ in 1:N
            added = f[1] .* D[1] .+ f[2] .* D[2] .+ f[3] .* D[3]
            @test all(abs.((F1[σ] .- F0[σ]) .- added) .<= 8 * eps() .* (abs.(F1[σ]) .+ abs.(F0[σ])))
            @test F1[σ] == F1[σ]'
        end
        ref_field = sum(f[k] * sum(Ps[σ] .* D[k]) for σ in 1:N, k in 1:3) - sum(a.Z * sum(f .* a.position) for a in mol.atoms)
        bound = n^2 * eps() * sum(abs(f[k]) * sum(abs.(Ps[σ] .* D[k])) for σ in 1:N, k in 1:3) +
            9 * eps() * sum(a.Z * sum(abs.(f .* a.position)) for a in mol.atoms)
        println("field: builder N = $(N), $(nameof(typeof(path))): field term − definition = $(e1.field - ref_field), bound $(bound)")
        @test abs(e1.field - ref_field) <= bound
        @test (e1.one_electron, e1.coulomb, e1.exchange, e1.xc, e1.hubbard, e1.vdw, e1.solvation, e1.entropy, e1.nuclear) ==
            (e0.one_electron, e0.coulomb, e0.exchange, e0.xc, e0.hubbard, e0.vdw, e0.solvation, e0.entropy, e0.nuclear)
        @test e0.field == 0
        close(inner)
        close(b)
    end
end

@testitem "field: argument errors" setup = [Fixtures, FockRef] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, WithField, fock_builder, fock!, SCFOptions, run_scf
    using StaticArrays: SVector
    bs, mol, S, H = water_setup(Fixtures.water())
    n = bs.nao
    @test_throws "scf: WithField needs a finite field" WithField(HartreeFock(DirectJK()), SVector(0.0, NaN, 0.0))
    @test_throws "scf: WithField needs a finite field" WithField(HartreeFock(DirectJK()), SVector(Inf, 0.0, 0.0))
    b = fock_builder(WithField(HartreeFock(DirectJK()), SVector(0.0, 0.0, 0.01)), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    P, C, occ = zeros(n, n), zeros(n, n), zeros(n)
    @test_throws "scf: fock! needs F that shares no memory with the builder" fock!((b.D[3],), b, (P,), (C,), (occ,))
    @test_throws "scf: fock! needs F of axes" fock!((zeros(2, 2),), b, (P,), (C,), (occ,))
    @test_throws "scf: fock! needs F of axes" fock!((OffsetArray(zeros(n, n), 0:(n - 1), 0:(n - 1)),), b, (P,), (C,), (occ,))
    # The checks of the inner builder run through the wrapper.
    @test_throws "scf: fock! needs F and P of size" fock!((zeros(n, n),), b, (zeros(2, 2),), (C,), (occ,))
    close(b)
    # The checks of the inner builder's configuration run before any integral.
    @test_throws "scf: fock_builder needs nworkers ≥ 1" fock_builder(
        WithField(HartreeFock(DirectJK()), SVector(0.0, 0.0, 0.01)), RestrictedReference(), bs, mol, S, H; nworkers = 0, memory_limit_bytes = 10^8,
    )
    @test_throws "integrals: PackedJKWorkspace needs" run_scf(
        RestrictedReference(), mol, bs, WithField(HartreeFock(QuantumEngine.SCF.PackedJK()), SVector(0.0, 0.0, 0.01));
        options = SCFOptions(nworkers = 2, memory_limit_bytes = Int(QuantumEngine.Integrals._packed_eri_bytes(Float64, bs.nao))),
    )
end

# The field of the builder in `Float32`: the dipole matrices and the field are converted to the
# builder's type, the Fock matrices are `Float32`.
@testitem "field: Float32" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, WithField, fock_builder, fock!, EnergyComponents
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using StaticArrays: SVector
    mol = Fixtures.h2()
    bs = build_basis(mol, "sto-3g", Float32)
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    b = fock_builder(WithField(HartreeFock(DirectJK()), SVector(0.0, 0.0, 0.01)), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    @test b.f isa SVector{3, Float32} && eltype(b.D[1]) === Float32 && b.nuclear isa Float32
    P = Float32[0.5 0.5; 0.5 0.5]
    F = zeros(Float32, 2, 2)
    e = fock!((F,), b, (P,), (zeros(Float32, 2, 2),), (zeros(Float32, 2),))
    @test e isa EnergyComponents{Float32}
    @test e.field ≈ 0.01f0 * sum(P .* b.D[3]) rtol = 1.0f-5
    close(b)
end

# A decorator wraps a decorated builder: two nested fields act as their sum. Class (b): the F
# difference is a sum of products with one rounding each, 8 eps |F| per entry, and the energy term
# is two sums of n² products, 2 n² eps Σ|P D_k f_k|, and two of nine products of the nuclei, 18 eps Σ|f_k Z R_k|.
@testitem "field: nested" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, WithField, FieldBuilder, fock_builder, fock!
    using QuantumEngine.Integrals: dipole
    using StaticArrays: SVector
    using Random: MersenneTwister
    # `Σ_A Z_A R_A` of the fixture is zero; the shift makes the energy of the nuclei nonzero.
    bs, mol, S, H = water_setup(Molecule([Atom(a.symbol, a.position .+ [0.3, -0.8, 1.1]) for a in Fixtures.water().atoms]))
    n = bs.nao
    D = dipole(bs)
    f1, f2 = SVector(0.003, -0.002, 0.01), SVector(-0.001, 0.004, 0.002)
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    ref = RestrictedReference()
    nested = fock_builder(WithField(WithField(HartreeFock(DirectJK()), f1), f2), ref, bs, mol, S, H; kw...)
    single = fock_builder(WithField(HartreeFock(DirectJK()), f1 + f2), ref, bs, mol, S, H; kw...)
    @test nested isa FieldBuilder{Float64, <:FieldBuilder}
    A = rand(MersenneTwister(3), n, n)
    P = (A + A') / 20
    C, occ = (zeros(n, n),), (zeros(n),)
    Fn, Fs = (zeros(n, n),), (zeros(n, n),)
    en = fock!(Fn, nested, (P,), C, occ)
    es = fock!(Fs, single, (P,), C, occ)
    println("field: nested − summed field term = $(en.field - es.field), F difference max = $(maximum(abs, Fn[1] - Fs[1]))")
    g = abs.(f1) + abs.(f2)
    @test abs(en.field - es.field) <= 2 * n^2 * eps() * sum(g[k] * sum(abs.(P .* D[k])) for k in 1:3) +
        18 * eps() * sum(a.Z * sum(g .* abs.(a.position)) for a in mol.atoms)
    @test all(abs.(Fn[1] .- Fs[1]) .<= 8 * eps() .* (abs.(Fn[1]) .+ abs.(Fs[1])))
    close(nested)
    close(single)
end

@testmodule HubbardRef begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, HartreeFock, DirectJK, SCFOptions, WithHubbard
    using QuantumEngine.Units: HARTREE_TO_EV
    using QuantumEngine.Basis: ao_range
    using LinearAlgebra: Symmetric, eigen, Diagonal, I

    export OPTIONS_U, U_O, hubbard_run, hubbard_terms, turned

    "The options of the converged runs."
    const OPTIONS_U = SCFOptions(energy_tol = 1.0e-10)

    "U = 4.0 eV on O, in hartree by the oracle's conversion (`hubbard.rs:59`)."
    const U_O = ["O" => 4.0 / HARTREE_TO_EV]

    """
        hubbard_run(ref, mol, basis, U; projection = :spherical, options = OPTIONS_U, kw...) -> SCFResult

    The Hartree–Fock run of `mol` in `basis` on `DirectJK` with the Hubbard parameters `U`.
    """
    hubbard_run(ref, mol, basis::AbstractString, U; projection = :spherical, options = OPTIONS_U, kw...) =
        run_scf(ref, mol, build_basis(mol, basis), WithHubbard(HartreeFock(DirectJK()), U; projection); options, kw...)

    "`mol` turned by the angle `θ` about the axis `u` through the origin (Rodrigues' formula)."
    function turned(mol, u, θ)
        x, y, z = u ./ sqrt(sum(abs2, u))
        K = [0 -z y; z 0 -x; -y x 0]
        R = I + sin(θ) * K + (1 - cos(θ)) * K^2
        return Molecule([Atom(a.symbol, R * a.position) for a in mol.atoms]; charge = mol.charge, multiplicity = mol.multiplicity)
    end

    """
        pure_matrix(bs) -> T

    The block-diagonal matrix that takes the shells of `bs`, up to d shells, to functions of pure angular momentum: the five d
    functions `√¾ (xx − yy)`, `zz − ½ xx − ½ yy`, `xy`, `xz` and `yz` and the s function `(xx + yy + zz)/√5`, in the
    normalized components xx, yy, zz, xy, xz, yz, whose overlaps between two of the first three are 1/3.
    """
    function pure_matrix(bs)
        T = Matrix{Float64}(I, bs.nao, bs.nao)
        for sh in bs.shells
            sh.l < 2 && continue
            sh.l == 2 || error("pure_matrix holds s, p and d shells")
            q = sqrt(0.75)
            T[ao_range(sh), ao_range(sh)] = [
                q -0.5 0 0 0 1 / sqrt(5)
                -q -0.5 0 0 0 1 / sqrt(5)
                0 1 0 0 0 1 / sqrt(5)
                0 0 1 0 0 0
                0 0 0 1 0 0
                0 0 0 0 1 0
            ]
        end
        return T
    end

    """
        hubbard_terms(bs, mol, S, P, U; floor = 0.0, projection = :spherical) -> (E_U, V)

    The +U energy and its Fock terms, formed here from their definitions. In the basis of the columns of `T`
    (`pure_matrix(bs)`, or the identity for `:cartesian`), with the overlap `S′ = Tᵀ S T` and the density `T⁻¹ P_σ T⁻ᵀ`: `S½` from
    the eigenpairs of `S′`, each eigenvalue raised to `floor`, `P′_σ = S½ T⁻¹ P_σ T⁻ᵀ S½`, on each non-ghost atom whose
    symbol is a key of `U` the blocks `n_σ` of `P′_σ` on its five d functions of every d shell (`:cartesian`: on all components of its
    d and f shells) (with one density `P`, the total, both spins take `n = P′/2`), `E_U = Σ_A Σ_σ (U_A/2)(tr n_σ − tr n_σ²)` and
    `V_σ = T⁻ᵀ S½ V_A,σ S½ T⁻¹` with `V_A,σ = U_A (½ I − n_σ)` on the block. With one density `V[1]` is
    `∂E_U/∂P` (the α copy, as the oracle adds it, `scf_cycle.rs:712`).
    """
    function hubbard_terms(bs, mol, S, P::Tuple, U; floor = 0.0, projection = :spherical)
        T = projection === :spherical ? pure_matrix(bs) : Matrix{Float64}(I, bs.nao, bs.nao)
        e = eigen(Symmetric(T' * Matrix(S) * T))
        Sh = e.vectors * Diagonal(sqrt.(max.(e.values, floor))) * e.vectors'
        L = (Sh + Sh') / 2 * inv(T)
        restricted = length(P) == 1
        Pp = [L * Matrix(p) * L' for p in P]
        n = bs.nao
        V = ntuple(_ -> zeros(n, n), length(P))
        E = 0.0
        for (a, atom) in enumerate(mol.atoms)
            atom.ghost && continue
            k = findfirst(p -> first(p) == atom.symbol, U)
            isnothing(k) && continue
            u = last(U[k])
            aos = Int[]
            for sh in bs.shells
                sh.atom == a && sh.l in (2, 3) && append!(aos, projection === :spherical ? ao_range(sh)[1:5] : ao_range(sh))
            end
            isempty(aos) && continue
            for σ in 1:(restricted ? 2 : length(P))
                nσ = Pp[restricted ? 1 : σ][aos, aos] .* (restricted ? 0.5 : 1.0)
                E += (u / 2) * (sum(nσ[i, i] for i in axes(nσ, 1)) - sum(nσ .* nσ'))
                restricted && σ == 2 && continue
                Vb = zeros(n, n)
                Vb[aos, aos] = u .* (0.5 .* [i == j for i in eachindex(aos), j in eachindex(aos)] .- nσ)
                V[σ] .+= L' * Vb * L
            end
        end
        return E, V
    end
end

# Class (a): the UHF parity tolerance, `tolerance(case, "total_energy")` (uhf.energy, 1e-7 Ha). The
# unrestricted oracle energy is the Dudarev energy (`uhf.rs:198-208`) on Cartesian components. The default run meets it, so
# the accurate Boys function is used. Measured, run minus capture: -5.9e-11 Ha (17 iterations;
# E_U = 0.0709503 Ha).
@testitem "hubbard: parity" setup = [Fixtures, HubbardRef, OracleHarness] begin
    using QuantumEngine.SCF: UnrestrictedReference
    case = "o2_uhf_631gs_hubbard_1e10"
    r = hubbard_run(UnrestrictedReference(), Fixtures.o2_triplet(), "6-31g*", U_O; projection = :cartesian)
    d = r.energy - OracleHarness.reference(case, "total_energy")
    println("hubbard: O2 UHF/6-31G*, $(r.iterations) iterations, E − capture = $(d), E_U = $(r.energy_components.hubbard)")
    @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    @test r.energy_components.hubbard != 0
end

# The oracle's restricted +U energy is the Dudarev energy `½ tr(P (H + F)) − ½ tr(P V) + E_U`
# (`scf_cycle.rs:477-479`), as QuantumEngine's with the Cartesian projection. Class (a): the HF parity tolerance,
# `tolerance(case, "total_energy")` (hf.energy, 1e-9 Ha). Measured: run minus capture −1.1e-12 Ha (17 iterations).
@testitem "hubbard: restricted parity" setup = [Fixtures, HubbardRef, OracleHarness] begin
    using QuantumEngine.SCF: RestrictedReference
    case = "water_rhf_631gs_hubbard_1e10"
    r = hubbard_run(RestrictedReference(), Fixtures.water(), "6-31g*", U_O; projection = :cartesian)
    d = r.energy - OracleHarness.reference(case, "total_energy")
    println("hubbard: water RHF/6-31G*, $(r.iterations) iterations, E − capture = $(d), E_U = $(r.energy_components.hubbard)")
    @test abs(d) <= OracleHarness.tolerance(case, "total_energy")
    @test r.energy_components.hubbard != 0
end

# U = 0 skips the atom, and an atom with no d or f shell has nothing to project: both runs are the
# undecorated run, bit for bit, under both references.
@testitem "hubbard: zero U" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, run_scf, HartreeFock, DirectJK
    mol = Fixtures.water()
    for ref in (RestrictedReference(), UnrestrictedReference())
        for (basis, U) in (("6-31g*", ["O" => 0.0]), ("6-31g", U_O))
            r0 = run_scf(ref, mol, build_basis(mol, basis), HartreeFock(DirectJK()); options = OPTIONS_U)
            r = hubbard_run(ref, mol, basis, U)
            @test r.energy == r0.energy
            @test r.density == r0.density
            @test r.iterations == r0.iterations
            @test r.energy_components.hubbard == 0
        end
    end
end

# Closed-shell water: the unrestricted +U run is the restricted one (n = P′/2 per spin), class (c)
# 1e-11 Ha, both at 1e-10; a wrong spin factor moves the energy by the order of E_U (0.03 Ha). Measured:
# 7.1e-14 Ha. The E_U term is first order in the difference of the two converged densities, where the
# total energy is second order: measured 5.4e-12 Ha, bounded by 1e-10.
@testitem "hubbard: unrestricted" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    mol = Fixtures.water()
    ru = hubbard_run(UnrestrictedReference(), mol, "6-31g*", U_O)
    rr = hubbard_run(RestrictedReference(), mol, "6-31g*", U_O)
    println("hubbard: unrestricted − restricted = $(ru.energy - rr.energy), E_U difference = $(ru.energy_components.hubbard - rr.energy_components.hubbard)")
    @test abs(ru.energy - rr.energy) <= 1.0e-11
    @test abs(ru.energy_components.hubbard - rr.energy_components.hubbard) <= 1.0e-10
end

# The builder adds the +U Fock terms to the inner builder's F and reports E_U; the other terms are
# the inner builder's. Compared with `hubbard_terms`, whose S½ comes from another eigensolver.
# Class (b): both sides form S½ from a backward-stable eigensolver (relative backward error a few
# n eps in S), and S½ amplifies a relative perturbation of S by at most √κ(S)/2; the products with
# V and P add ‖S½‖² = λ_max(S). So the F difference is bounded by c n eps √κ λ_max max|V| and the
# E_U difference, whose first-order change is tr(V δP′), by c n eps √κ Σ_σ Σ|V_σ ∘ P_σ|, with c = 4
# for the two solvers and the matrix-product sums (whose order differs between BLAS libraries).
# Water/6-31G*: n = 19, κ = 210; the bounds are 7.7e-14 and 8.4e-14 for F, 1.5e-14 and 3.2e-14 for
# E_U; measured 7.8e-16 and 9.8e-16 for F, 2.1e-17 and 6.2e-17 Ha for E_U (one and two densities).
# F, the correlated block and the +U term stay exactly symmetric. The spherical projection runs in def2-SVPD, which has two d
# shells on O that share one block; measured 7.7e-16 and 8.3e-16 for F, 9.7e-17 and 8.3e-17 Ha for E_U.
@testitem "hubbard: builder" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, UnrestrictedReference, WithHubbard, fock_builder, fock!
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using LinearAlgebra: Symmetric, eigvals
    using Random: MersenneTwister
    mol = Fixtures.water()
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    for ref in (RestrictedReference(), UnrestrictedReference()), (projection, basis, blocks) in ((:cartesian, "6-31g*", [6]), (:spherical, "def2-svpd", [10]))
        bs = build_basis(mol, basis)
        S, H = overlap(bs), core_hamiltonian(bs, mol)
        n = bs.nao
        N = QuantumEngine.SCF.nspin(ref)
        P = ntuple(N) do σ
            A = rand(MersenneTwister(σ), n, n)
            (A + A') / 20
        end
        C, occ = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n), N)
        b = fock_builder(WithHubbard(HartreeFock(DirectJK()), U_O; projection), ref, bs, mol, S, H; kw...)
        @test diff(b.ptr) == blocks
        b0 = fock_builder(HartreeFock(DirectJK()), ref, bs, mol, S, H; kw...)
        F, F0 = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n, n), N)
        e = fock!(F, b, P, C, occ)
        e0 = fock!(F0, b0, P, C, occ)
        E_U, V = hubbard_terms(bs, mol, S, P, U_O; projection)
        dV = maximum(maximum(abs, F[σ] - F0[σ] - V[σ]) for σ in 1:N)
        println("hubbard: builder, $(projection), N = $(N), E_U − reference = $(e.hubbard - E_U), max |ΔF − V| = $(dV)")
        λ = eigvals(Symmetric(S))
        c = 4 * n * eps() * sqrt(λ[end] / λ[1])
        @test abs(e.hubbard - E_U) <= c * sum(sum(abs.(V[σ] .* P[σ])) for σ in 1:N)
        @test dV <= c * λ[end] * maximum(maximum(abs, V[σ]) for σ in 1:N)
        @test all(F[σ] == transpose(F[σ]) for σ in 1:N)
        # The scratch holds the last channel's correlated block and +U term, each exactly symmetric.
        @test b.M == transpose(b.M) && b.G == transpose(b.G)
        @test (e.one_electron, e.coulomb, e.exchange, e.field) == (e0.one_electron, e0.coulomb, e0.exchange, e0.field)
        close(b)
        close(b0)
    end
    # The d and the f shells of an atom are separate blocks of pure functions, and one block of Cartesian components.
    copper = Molecule([Atom("Cu", [0.0, 0.0, 0.0])]; multiplicity = 2)
    cbs = build_basis(copper, "def2-svp")
    for (projection, blocks) in ((:spherical, [10, 7]), (:cartesian, [22]))
        idx, ptr, u = QuantumEngine.SCF._hubbard_blocks(Float64, WithHubbard(HartreeFock(DirectJK()), ["Cu" => 0.1]; projection), cbs, copper)
        @test diff(ptr) == blocks && length(idx) == sum(blocks) && length(u) == length(blocks)
    end
    # A ghost atom carries the shells of its element but no electrons of its own: its symbol never
    # selects it, so the builder adds nothing.
    gmol = Molecule([mol.atoms; Atom("O@", [0.0, 0.0, 6.0])])
    gbs = build_basis(gmol, "6-31g*")
    gS, gH = overlap(gbs), core_hamiltonian(gbs, gmol)
    gn = gbs.nao
    gb = fock_builder(WithHubbard(HartreeFock(DirectJK()), ["O@" => 0.15]), RestrictedReference(), gbs, gmol, gS, gH; kw...)
    gb0 = fock_builder(HartreeFock(DirectJK()), RestrictedReference(), gbs, gmol, gS, gH; kw...)
    gP = (fill(0.01, gn, gn),)
    gF, gF0 = (zeros(gn, gn),), (zeros(gn, gn),)
    @test fock!(gF, gb, gP, (zeros(gn, gn),), (zeros(gn),)).hubbard == 0
    fock!(gF0, gb0, gP, (zeros(gn, gn),), (zeros(gn),))
    @test gF == gF0
    close(gb)
    close(gb0)
end

# The Fock term is the derivative of E_U: a central difference of the builder's E_U along a symmetric
# direction Δ equals tr(Δ V). E_U is quadratic in P, so the central difference is exact up to
# rounding. Class (c): measured at most 2.5e-14 (tr(Δ V) = -0.552) over both projections and references, bounded
# by 1e-12.
@testitem "hubbard: Fock is the energy derivative" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, UnrestrictedReference, WithHubbard, fock_builder, fock!
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    n = bs.nao
    for ref in (RestrictedReference(), UnrestrictedReference()), projection in (:spherical, :cartesian)
        N = QuantumEngine.SCF.nspin(ref)
        b = fock_builder(WithHubbard(HartreeFock(DirectJK()), U_O; projection), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        b0 = fock_builder(HartreeFock(DirectJK()), ref, bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
        rng = MersenneTwister(7)
        sym(A) = (A + A') / 2
        P = ntuple(_ -> sym(rand(rng, n, n)) / 10, N)
        Δ = ntuple(_ -> sym(rand(rng, n, n)), N)
        C, occ = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n), N)
        F, F0 = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n, n), N)
        fock!(F, b, P, C, occ)
        fock!(F0, b0, P, C, occ)
        h = 1.0e-4
        Ep = fock!(ntuple(_ -> zeros(n, n), N), b, P .+ h .* Δ, C, occ).hubbard
        Em = fock!(ntuple(_ -> zeros(n, n), N), b, P .- h .* Δ, C, occ).hubbard
        fd = (Ep - Em) / (2h)
        an = sum(sum((F[σ] - F0[σ]) .* Δ[σ]) for σ in 1:N)
        println("hubbard: derivative, $(projection), N = $(N), tr(ΔV) = $(an), central difference − tr(ΔV) = $(fd - an)")
        @test abs(fd - an) <= 1.0e-12
        close(b)
        close(b0)
    end
end

# Each transformed shell is orthonormal, so its self-overlap is diagonal with one value for every angular momentum;
# the first 2l + 1 columns are harmonic polynomials, whose Laplacian vanishes, and the other columns are not: the largest
# coefficient of a Laplacian is 1.1e-14 on a pure column and at least 2.7 on another. Class (c): `Tᵀ S T` deviates from the identity by at most
# 1.6e-15 and `T⁻¹ T` by as little, bounded by 16 eps.
@testitem "hubbard: spherical transform" begin
    using QuantumEngine
    using QuantumEngine.Basis: Shell, BasisSet, ncart, cartesian_component, primitive_norm
    using QuantumEngine.Integrals: overlap
    using QuantumEngine.SCF: SCF, PURE_TRANSFORMS, PURE_DUALS
    using LinearAlgebra: I
    # The constants are built while the package loads, where line counting does not see them; the same constructions run again here.
    d = SCF._pure_transform(2, ones(1, 1))
    f = SCF._pure_transform(3, Matrix(1.0I, 3, 3))
    rebuilt = (d, f, SCF._pure_transform(4, d), SCF._pure_transform(5, f))
    for (transforms, duals) in ((PURE_TRANSFORMS, PURE_DUALS), (rebuilt, map(SCF._pure_dual, 2:5, rebuilt))), l in 2:5
        T = transforms[l - 1]
        n = ncart(l)
        bs = BasisSet{Float64}([Shell{Float64}([0.1, -0.4, 0.2], 1, l, [0.9], [1.0], 0)], n, "one shell")
        @test size(T) == (n, n)
        dev = maximum(abs, T' * overlap(bs) * T - I)
        # The coefficients of the monomials, and the Laplacian of each column on the monomials of degree l − 2.
        components = [cartesian_component(l, i) for i in 1:n]
        A = [primitive_norm(1.0, components[i]...) / primitive_norm(1.0, l, 0, 0) for i in 1:n] .* T
        laplacian = zeros(ncart(l - 2), n)
        for (j, b) in enumerate(cartesian_component(l - 2, j) for j in 1:ncart(l - 2)), k in 1:3
            a = ntuple(d -> b[d] + (d == k ? 2 : 0), 3)
            laplacian[j, :] .+= a[k] * (a[k] - 1) .* A[findfirst(==(a), components), :]
        end
        harmonic = [maximum(abs, laplacian[:, q]) for q in 1:n]
        println("hubbard: transform, l = $(l), overlap − 1 = $(dev), largest Laplacian of a pure column $(maximum(harmonic[1:(2l + 1)])), smallest of the others $(minimum(harmonic[(2l + 2):n]))")
        @test dev <= 16 * eps()
        @test maximum(abs, duals[l - 1]' * T - I) <= 16 * eps()
        @test count(<(1.0e-12), harmonic) == 2l + 1
        @test all(<(1.0e-12), harmonic[1:(2l + 1)])
    end
    d = PURE_TRANSFORMS[1][:, 6]
    @test all(isapprox.(d[1:3], 1 / sqrt(5); rtol = 4 * eps())) && all(iszero, d[4:6])
end

@testitem "hubbard: the spherical transform holds the StrictMode policy" tags = [:checks] begin
    using QuantumEngine.SCF: SCF
    using StrictModeTest: test_signatures
    sigs = Any[(SCF._pure_transform, (Int, Matrix{Float64})), (SCF._pure_dual, (Int, Matrix{Float64}))]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

# The energy does not depend on the orientation of the molecule. The bound is the stopping error of two runs, each converged to
# 1e-10 Ha; measured -4.0e-13 (O2) and 1.1e-13 Ha (CO). The Cartesian projection fails the same check, by -9.1e-5 and
# 4.0e-5 Ha, so the rotation is a generic one: a quarter turn about an axis only permutes
# the Cartesian components. In CO the d shell of C carries no U, and its s contaminant has to be split off all the same;
# 6-311+G* gives it another exponent than the d shell of O.
@testitem "hubbard: rotation" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    o2 = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 2.283])]; multiplicity = 3)
    co = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("C", [0.0, 0.0, 2.132])])
    for (name, basis, ref, mol) in (("O2", "6-31g*", UnrestrictedReference(), o2), ("CO", "6-311+g*", RestrictedReference(), co)), projection in (:spherical, :cartesian)
        E(m) = hubbard_run(ref, m, basis, U_O; projection).energy
        δ = E(turned(mol, (1, 2, 3), 0.7)) - E(mol)
        println("hubbard: rotation, $(name), $(projection), E(turned) − E = $(δ)")
        if projection === :spherical
            @test abs(δ) <= 2.0e-10
        else
            @test abs(δ) > 1.0e-6
        end
    end
end

# The eigenvalues of every occupation matrix of a converged run lie in [0, 1]: the orbitals are orthonormal and the
# density of one spin has occupations 0 and 1. Class (b): S½ is rounded within 4 n eps √κ λ_max (see "hubbard: builder"), 1e-12 for n = 30.
# Measured, the smallest eigenvalue is -4.8e-17 and the largest 0.26.
@testitem "hubbard: occupations" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: UnrestrictedReference, HartreeFock, DirectJK, WithHubbard, fock_builder
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using LinearAlgebra: Symmetric, eigvals
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g*")
    ref = UnrestrictedReference()
    for (projection, K) in ((:spherical, 5), (:cartesian, 6))
        r = hubbard_run(ref, mol, "6-31g*", U_O; projection)
        b = fock_builder(WithHubbard(HartreeFock(DirectJK()), U_O; projection), ref, bs, mol, overlap(bs), core_hamiltonian(bs, mol); nworkers = 1, memory_limit_bytes = 10^8)
        λ = [eigvals(Symmetric(b.Sc[:, k]' * P * b.Sc[:, k])) for P in r.density for k in (1:K, (K + 1):(2K))]
        close(b)
        println("hubbard: occupations, $(projection), smallest $(minimum(minimum, λ)), largest $(maximum(maximum, λ)), tr n = $(sum.(λ)), E_U = $(r.energy_components.hubbard)")
        @test size(b.Sc, 2) == 2K
        @test all(v -> all(x -> -1.0e-12 <= x <= 1 + 1.0e-12, v), λ)
    end
end

# The d shell of Cu²⁺ in the field of four charges −1, 4.3 bohr from it in a square: the occupation of the correlated orbitals and E_U of both projections at two orientations 45° apart
# about the axis of the ion, on one density without a U and on that density turned with the ion. The numbers of any density turn with it, so
# the run stops at a loose threshold. The spherical projection gives the same numbers, class (b) within the bound of
# "hubbard: builder", 4 n eps √κ λ_max of the numbers; measured 8.9e-16 in tr n and 3.2e-17 Ha in E_U. Those of the
# Cartesian one hold the s function of each d shell, and differ by 2.3e-3 in tr n and 4.1e-5 Ha in E_U.
@testitem "hubbard: copper in four charges" tags = [:checks] setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: UnrestrictedReference, HartreeFock, PackedJK, DirectJK, WithHubbard, SCFOptions, fock_builder, run_scf
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine.Units: HARTREE_TO_EV
    using QuantumEngine: PointCharge
    using StaticArrays: SVector
    using QuantumEngine.Basis: ao_range, ncart, cartesian_component, primitive_norm
    corners(θ) = [PointCharge(-1.0, 4.3 .* SVector(cos(θ + k * π / 2), sin(θ + k * π / 2), 0.0)) for k in 0:3]
    ion(θ = 0.0) = Molecule([Atom("Cu", zeros(3))]; charge = 2, multiplicity = 2, point_charges = corners(θ))
    ref = UnrestrictedReference()
    basis(mol) = build_basis(mol, "def2-svp")
    r = run_scf(
        ref, ion(), basis(ion()), HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-3, commutator_tol = 2.0e-2, density_tol = 1.0e-1, max_iterations = 200, nworkers = 2),
    )
    # The components of a function turned by θ about z: xᵃ yᵇ zᶜ becomes (x cos θ + y sin θ)ᵃ (y cos θ − x sin θ)ᵇ zᶜ.
    function component_rotation(l, θ)
        components = [cartesian_component(l, i) for i in 1:ncart(l)]
        norm(c) = primitive_norm(1.0, c...)
        D = zeros(ncart(l), ncart(l))
        for (j, (a, b, c)) in enumerate(components), p in 0:a, q in 0:b
            i = findfirst(==((p + b - q, a - p + q, c)), components)
            D[i, j] += binomial(a, p) * cos(θ)^p * sin(θ)^(a - p) * binomial(b, q) * cos(θ)^q * (-sin(θ))^(b - q) * norm(components[j]) / norm(components[i])
        end
        return D
    end
    D = zeros(size(r.density[1]))
    for sh in basis(ion()).shells
        D[ao_range(sh), ao_range(sh)] = component_rotation(sh.l, π / 4)
    end
    function numbers(mol, P, projection)
        bs = basis(mol)
        S = overlap(bs)
        b = fock_builder(WithHubbard(HartreeFock(DirectJK()), ["Cu" => 4.0 / HARTREE_TO_EV]; projection), ref, bs, mol, S, core_hamiltonian(bs, mol); nworkers = 1, memory_limit_bytes = 10^9)
        n = map(p -> b.Sc' * p * b.Sc, P)
        blocks = [b.ptr[k]:(b.ptr[k + 1] - 1) for k in eachindex(b.u)]
        E_U = sum(b.u[k] / 2 * (sum(nσ[i, i] for i in blocks[k]) - sum(abs2, nσ[blocks[k], blocks[k]])) for nσ in n for k in eachindex(blocks))
        close(b)
        # The turned density has the electrons of the ion.
        return (sum(sum(p .* S) for p in P), sum(n[1][i, i] for i in axes(n[1], 1)), sum(n[2][i, i] for i in axes(n[2], 1)), E_U)
    end
    for projection in (:spherical, :cartesian)
        a = numbers(ion(), r.density, projection)
        b = numbers(ion(π / 4), map(p -> D * p * D', r.density), projection)
        println("hubbard: Cu²⁺ in four charges, $(projection), tr n = $(a[2:3]), E_U = $(a[4]); turned by 45°: change $(b .- a)")
        @test b[1] ≈ a[1] rtol = 1.0e-12
        if projection === :spherical
            @test maximum(abs, b .- a) <= 1.0e-13
        else
            @test maximum(abs, b[2:4] .- a[2:4]) > 1.0e-5
        end
    end
end

# The input's hubbard block is the run of `WithHubbard` with each U converted from eV as the oracle
# converts it; the default J/K path for water is `PackedJK`.
@testitem "hubbard: input stage" setup = [Fixtures, InputRef, HubbardRef] begin
    using QuantumEngine.SCF: run_scf, HartreeFock, PackedJK, WithHubbard, SCFOptions, RestrictedReference
    using QuantumEngine.Input: HubbardU, parse_inp
    water = Fixtures.water()
    s, r, log = run_input(mk(water; basis = "6-31g*", scf_convergence = 1.0e-10, hubbard = [HubbardU("O", 4.0)]))
    direct = run_scf(
        RestrictedReference(), water, build_basis(water, "6-31g*"), WithHubbard(HartreeFock(PackedJK()), U_O);
        options = SCFOptions(energy_tol = 1.0e-10),
    )
    @test s.energy == direct.energy
    @test r.energy_components.hubbard == direct.energy_components.hubbard != 0
    @test occursin("scf: Hubbard U on the spherical d and f orbitals", log)
    cinp = mk(water; basis = "6-31g*", scf_convergence = 1.0e-10, hubbard = [HubbardU("O", 4.0)], hubbard_projection = :cartesian)
    cs, _, clog = run_input(cinp)
    cdirect = run_scf(
        RestrictedReference(), water, build_basis(water, "6-31g*"), WithHubbard(HartreeFock(PackedJK()), U_O; projection = :cartesian);
        options = SCFOptions(energy_tol = 1.0e-10),
    )
    @test cs.energy ≈ cdirect.energy rtol = 8 * eps()
    @test abs(cs.energy - s.energy) > 1.0e-6
    @test occursin("scf: Hubbard U on the cartesian d and f orbitals", clog)
    # An unknown or a missing word is an error, and in lenient mode a warning that leaves the default.
    atom = "geometry\nO 0 0 0\nend\n"
    for (line, case) in (("hubbard_projection zzz\n", :unknown_value), ("hubbard_projection\n", :missing_value))
        @test_throws "`hubbard_projection`" parse_inp(line * atom)
        lenient = parse_inp(line * atom; lenient = true)
        @test lenient.input.hubbard_projection === :spherical && only(lenient.warnings).case === case
    end
    # U below the oracle's 1e-10 eV is skipped (`hubbard.rs:57`): the run is the undecorated one.
    s0, _, _ = run_input(mk(water; basis = "6-31g*", scf_convergence = 1.0e-10))
    st, _, _ = run_input(mk(water; basis = "6-31g*", scf_convergence = 1.0e-10, hubbard = [HubbardU("O", 5.0e-11)]))
    @test st.energy == s0.energy
end

@testitem "hubbard: argument errors" setup = [Fixtures] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, WithHubbard, fock_builder, fock!, exact_exchange, on_iteration!
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine.Basis: BasisSet, Shell
    m = HartreeFock(DirectJK())
    @test_throws "scf: WithHubbard needs a finite U for O, got Inf" WithHubbard(m, ["O" => Inf])
    @test_throws "scf: WithHubbard gives O twice" WithHubbard(m, ["O" => 0.1, "O" => 0.2])
    @test_throws "scf: the projection of WithHubbard is :spherical or :cartesian, got :pure" WithHubbard(m, ["O" => 0.1]; projection = :pure)
    two = WithHubbard(m, ["O" => 0.1, "H" => 0.2])
    @test two.projection === :spherical
    @test two.symbols == ["O", "H"]
    @test two.U ≈ [0.1, 0.2] rtol = 1.0e-15
    @test_throws "scf: WithHubbard needs one U per symbol, got 1 symbols and 2 values" WithHubbard{typeof(m)}(m, ["O"], [0.1, 0.2])
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    n = bs.nao
    b = fock_builder(WithHubbard(m, ["O" => 0.1]), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    @test exact_exchange(b) == 1
    @test isnothing(on_iteration!(b, zeros(n, n), S, 1))
    P, C, occ = (zeros(n, n),), (zeros(n, n),), (zeros(n),)
    @test_throws "scf: fock! needs F that shares no memory with the builder" fock!((b.G,), b, P, C, occ)
    @test_throws "scf: fock! needs F of axes 1:$(n) × 1:$(n), got 1:2 × 1:2" fock!((zeros(2, 2),), b, P, C, occ)
    close(b)
    # A basis set made by hand can hold an l = 6 shell, which no basis file here gives.
    h6 = BasisSet{Float64}([bs.shells; Shell{Float64}([0.0, 0.0, 0.0], 1, 6, [1.0], [1.0], n)], n + 28, "l = 6")
    @test_throws "scf: WithHubbard with the spherical projection takes shells up to l = 5, got l = 6" fock_builder(
        WithHubbard(m, ["O" => 0.1]), RestrictedReference(), h6, mol, zeros(n + 28, n + 28), zeros(n + 28, n + 28); nworkers = 1, memory_limit_bytes = 10^8,
    )
    @test_throws "scf: fock_builder needs S of size" fock_builder(WithHubbard(m, ["O" => 0.1]), RestrictedReference(), bs, mol, zeros(2, 2), H; nworkers = 1, memory_limit_bytes = 10^8)
end

# A field around the Hubbard decorator, and the Hubbard decorator around a field: at one density each
# nesting reports the field term of the field-only builder and the Hubbard term of the Hubbard-only
# builder (`==`: each term is formed from the same density by the same operations), and adds the
# sum of their Fock terms. Class (b): F and the sum differ by the rounding of three additions,
# 4 eps (|F_field| + |F_Hubbard| + |F_0|) per entry; measured at most 3.6e-15.
@testitem "hubbard: with a field" setup = [Fixtures, HubbardRef] begin
    using QuantumEngine.SCF: HartreeFock, DirectJK, RestrictedReference, UnrestrictedReference, WithHubbard, WithField, fock_builder, fock!
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using StaticArrays: SVector
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    S, H = overlap(bs), core_hamiltonian(bs, mol)
    n = bs.nao
    kw = (nworkers = 1, memory_limit_bytes = 10^8)
    f = SVector(0.003, -0.002, 0.01)
    hf = HartreeFock(DirectJK())
    for ref in (RestrictedReference(), UnrestrictedReference())
        N = QuantumEngine.SCF.nspin(ref)
        P = ntuple(N) do σ
            A = rand(MersenneTwister(10 + σ), n, n)
            (A + A') / 20
        end
        C, occ = ntuple(_ -> zeros(n, n), N), ntuple(_ -> zeros(n), N)
        run(m) = (b = fock_builder(m, ref, bs, mol, S, H; kw...); F = ntuple(_ -> zeros(n, n), N); e = fock!(F, b, P, C, occ); close(b); (e, F))
        e0, F0 = run(hf)
        ef, Ff = run(WithField(hf, f))
        eh, Fh = run(WithHubbard(hf, U_O))
        for m in (WithField(WithHubbard(hf, U_O), f), WithHubbard(WithField(hf, f), U_O))
            e, F = run(m)
            dF = maximum(maximum(abs, F[σ] - (Ff[σ] + Fh[σ] - F0[σ])) for σ in 1:N)
            println("hubbard: with a field, $(typeof(m).name.name), N = $(N), field − $(e.field - ef.field), hubbard − $(e.hubbard - eh.hubbard), max F difference $(dF)")
            @test e.field == ef.field
            @test e.hubbard == eh.hubbard
            @test all(all(abs.(F[σ] .- (Ff[σ] .+ Fh[σ] .- F0[σ])) .<= 4 * eps() .* (abs.(Ff[σ]) .+ abs.(Fh[σ]) .+ abs.(F0[σ]))) for σ in 1:N)
        end
    end
end

# A basis with the first O shell duplicated is nearly linearly dependent (the case of "rhf: lenient
# redundant basis"). The Hubbard builder takes S½ under the run's `lenient`: without it the run
# throws the orthogonalizer's NumericalError, and so does a builder made directly; with it the
# eigenvalue is raised to t = 1e-10, logged once by the state, and the run converges. Löwdin
# occupations depend on the basis, so E_U differs from the run without the duplicate (measured
# -1.34e-4 Ha); the builder of a lenient state is checked against the definition with S½ from the
# eigenvalues raised to t, at the converged density. Class (c): measured at most 1.4e-17 Ha over the two projections, bounded by
# 1e-14 (the raised direction enters S½ as √t v vᵀ in both, with v fixed by the duplicate). The spherical projection
# raises the eigenvalue of its own overlap matrix and logs that.
@testitem "hubbard: nearly linearly dependent basis" setup = [Fixtures, HubbardRef, OrthoSetup] begin
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions, SCFState, WithHubbard, fock_builder, fock!
    using QuantumEngine.Integrals: overlap, core_hamiltonian
    using QuantumEngine: NumericalError
    using QuantumEngine.IO: Logger, Normal
    mol = Fixtures.water()
    bs = duplicated_first_shell(build_basis(mol, "6-31g*"), 1.0)
    for projection in (:spherical, :cartesian)
        m = WithHubbard(HartreeFock(DirectJK()), U_O; projection)
        @test_throws NumericalError run_scf(RestrictedReference(), mol, bs, m; options = OPTIONS_U)
        @test_throws "the basis is nearly linearly dependent" fock_builder(
            m, RestrictedReference(), bs, mol, overlap(bs), core_hamiltonian(bs, mol); nworkers = 1, memory_limit_bytes = 10^8,
        )
        io = IOBuffer()
        r = run_scf(RestrictedReference(), mol, bs, m; options = SCFOptions(lenient = true), logger = Logger(io, devnull; verbosity = Normal))
        log = String(take!(io))
        E_U, _ = hubbard_terms(bs, mol, overlap(bs), r.density, U_O; floor = 1.0e-10, projection)
        st = SCFState(RestrictedReference(), mol, bs, m; options = SCFOptions(lenient = true))
        nao = bs.nao
        d = fock!((zeros(nao, nao),), st.builder, r.density, (zeros(nao, nao),), (zeros(nao),)).hubbard - E_U
        close(st)
        println("hubbard: lenient duplicated shell, $(projection), $(r.iterations) iterations, E_U = $(r.energy_components.hubbard), E_U − definition = $(d)")
        @test count("eigenvalues below", log) == 1
        @test count("scf: Hubbard U: 1 eigenvalues of the overlap of the spherical functions were raised (lenient)", log) == (projection === :spherical)
        @test occursin("they were raised to 1.0e-10 (lenient)", log)
        @test abs(d) <= 1.0e-14
    end
end

# A U whose symbol selects no orbital (no atom of that symbol, or none with a d or f shell in the
# basis) is not applied, as in the oracle, and is logged as a warning naming the symbol and the
# basis; the info line names only the applied U.
@testitem "hubbard: input U that selects nothing" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: HubbardU
    water = Fixtures.water()
    s0, _, _ = run_input(mk(water; basis = "6-31g", scf_convergence = 1.0e-10))
    s, r, log = run_input(mk(water; basis = "6-31g", scf_convergence = 1.0e-10, hubbard = [HubbardU("O", 4.0)]))
    @test s.energy == s0.energy
    @test r.energy_components.hubbard == 0
    @test occursin("⚠ Warning: scf: Hubbard U O 4.0 eV selects no orbital: no atom O has a d or f shell in basis 6-31g", log)
    @test !occursin("scf: Hubbard U O 4.0 eV\n", log)
    _, r2, log2 = run_input(mk(water; basis = "6-31g*", scf_convergence = 1.0e-10, hubbard = [HubbardU("H", 2.0), HubbardU("O", 4.0), HubbardU("Fe", 5.0)]))
    @test occursin("scf: Hubbard U O 4.0 eV\n", log2)
    @test occursin("Warning: scf: Hubbard U H 2.0 eV selects no orbital: no atom H has a d or f shell in basis 6-31g*", log2)
    @test occursin("Warning: scf: Hubbard U Fe 5.0 eV selects no orbital: no atom Fe has a d or f shell in basis 6-31g*", log2)
    @test !occursin("scf: Hubbard U H 2.0 eV\n", log2) && !occursin("scf: Hubbard U Fe 5.0 eV\n", log2)
    @test r2.energy_components.hubbard != 0
end

# The input runs every method decorated, with an empty U and the zero field when the input names
# none, and with its guess as a value; neither changes the run: the energy, the iteration count and
# the orbitals are those of the undecorated method with the typed guess.
@testitem "decorators: empty U, zero field and guess values change nothing" setup = [Fixtures, FockRef] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, DirectJK, RIJK, WithField, WithHubbard, FieldBuilder, HubbardBuilder
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference, SCFOptions, run_scf, fock_builder, StartGuess
    using QuantumEngine.SCF: DEFAULT_GUESS, GWH_GUESS, CORE_GUESS, SAD_GUESS, GWHGuess, CoreGuess, DefaultGuess, SADGuess
    using StaticArrays: SVector
    water = Fixtures.water()
    bs, mol, S, H = water_setup(water)
    options = SCFOptions(energy_tol = 1.0e-10)
    aux = build_basis(water, "def2-universal-jkfit")
    decorate(m) = WithField(WithHubbard(m, Pair{String, Float64}[]), zero(SVector{3, Float64}))
    for (ref, path) in ((RestrictedReference(), PackedJK()), (UnrestrictedReference(), RIJK(aux)))
        plain = run_scf(ref, water, bs, HartreeFock(path); options)
        wrapped = run_scf(ref, water, bs, decorate(HartreeFock(path)); options)
        @test wrapped.energy == plain.energy
        @test wrapped.iterations == plain.iterations
        @test wrapped.mo_coefficients == plain.mo_coefficients
    end
    # The decorators of an empty U and the zero field hold no scratch.
    b = fock_builder(decorate(HartreeFock(PackedJK())), RestrictedReference(), bs, mol, S, H; nworkers = 1, memory_limit_bytes = 10^8)
    @test b isa FieldBuilder && b.inner isa HubbardBuilder
    @test all(isempty, b.D) && isempty(b.inner.G) && isempty(b.inner.Sc)
    close(b)
    for (ref, typed, kind) in ((RestrictedReference(), DefaultGuess(), DEFAULT_GUESS), (UnrestrictedReference(), GWHGuess(), GWH_GUESS))
        a = run_scf(ref, water, bs, HartreeFock(PackedJK()); options, guess = typed)
        v = run_scf(ref, water, bs, HartreeFock(PackedJK()); options, guess = StartGuess{QuantumEngine.SCF.nspin(ref), Float64}(kind))
        @test v.energy == a.energy && v.iterations == a.iterations && v.mo_coefficients == a.mo_coefficients
    end
    sad = run_scf(UnrestrictedReference(), water, bs, HartreeFock(PackedJK()); options, guess = SADGuess())
    sadv = run_scf(
        UnrestrictedReference(), water, bs, HartreeFock(PackedJK());
        options, guess = StartGuess{2, Float64}(SAD_GUESS, zeros(Int, 3), zeros(Int, 3), QuantumEngine.SCF.DensityGuess{2, Float64}[]),
    )
    @test sadv.energy == sad.energy && sadv.iterations == sad.iterations
    # A Float64 density guess starts a Float32 run, which converges to the Float64 energy.
    r64 = run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); options)
    g64 = QuantumEngine.SCF.DensityGuess(r64.density, r64.mo_coefficients, r64.occupations)
    bs32 = build_basis(water, bs.name, Float32)
    r32 = run_scf(RestrictedReference(), water, bs32, HartreeFock(PackedJK()); options = SCFOptions{Float32}(), guess = g64)
    @test r32.energy isa Float32
    @test r32.energy ≈ r64.energy rtol = 1.0e-5
    # A StartGuess a caller gives is checked: a density guess holds exactly one density, and the
    # occupation rule of the atomic runs is not a guess to give.
    sg(kind) = StartGuess{1, Float64}(kind)
    @test_throws "scf: a StartGuess of kind DENSITY_GUESS needs one DensityGuess in density, got 0" run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); guess = sg(QuantumEngine.SCF.DENSITY_GUESS))
    @test_throws "scf: a StartGuess of kind SPHERICAL_GUESS is the occupation rule" run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); guess = sg(QuantumEngine.SCF.SPHERICAL_GUESS))
    @test_throws "scf: a StartGuess of 2 spin channels for a reference of 1" run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); guess = StartGuess{2, Float64}(CORE_GUESS))
    @test_throws "scf: a StartGuess of element type Float32 for a run in Float64" run_scf(RestrictedReference(), water, bs, HartreeFock(PackedJK()); guess = StartGuess{1, Float32}(DEFAULT_GUESS))
end
