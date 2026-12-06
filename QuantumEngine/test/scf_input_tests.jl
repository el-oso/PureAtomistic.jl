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

@testitem "input: non-HF method" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, PBE, AutoReference
    inp = mk(Fixtures.h2(); method = MethodSpec(PBE, AutoReference, (0, 0), 0.0))
    expect_section(() -> run_input(inp), "05-dft")
    @test_throws "method PBE is not Hartree–Fock" run_input(inp)
end

@testitem "input: solvation" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: SolvationSpec, PCM, SMD
    for model in (PCM, SMD)
        inp = mk(Fixtures.h2(); solvation = SolvationSpec(model = model))
        expect_section(() -> run_input(inp), "11-solvation")
    end
end

@testitem "input: dispersion" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: D3
    expect_section(() -> run_input(mk(Fixtures.h2(); dispersion = true)), "14-embedding §dispersion")
    expect_section(() -> run_input(mk(Fixtures.h2(); vdw_kernel = D3)), "14-embedding §dispersion")
end

@testitem "input: dmft" setup = [Fixtures, InputRef] begin
    expect_section(() -> run_input(mk(Fixtures.h2(); use_dmft = true)), "09-post-hf §DMFT")
end

@testitem "input: admm" setup = [Fixtures, InputRef] begin
    expect_section(() -> run_input(mk(Fixtures.h2(); admm = true)), "04-scf §ADMM")
end

@testitem "input: ediis" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: EDIIS
    expect_section(() -> run_input(mk(Fixtures.h2(); diis_method = EDIIS)), "04-scf §EDIIS")
end

@testitem "input: compute mode" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: GPU, Hybrid
    for mode in (GPU, Hybrid)
        expect_section(() -> run_input(mk(Fixtures.h2(); compute_mode = mode)), "16-gpu")
    end
end

@testitem "input: lattice" setup = [Fixtures, InputRef] begin
    using StaticArrays: SMatrix
    lattice = SMatrix{3, 3, Float64, 9}(10, 0, 0, 0, 10, 0, 0, 0, 10)
    expect_section(() -> run_input(mk(Fixtures.h2(); lattice)), "15-planewaves")
end

# The unbuilt-option checks run before any integral is computed: a run that throws logs nothing.
@testitem "input: unbuilt options throw before the run" setup = [Fixtures, InputRef] begin
    io = IOBuffer()
    inp = mk(Fixtures.h2(); admm = true)
    mol = molecule(inp)
    @test_throws NotImplemented QuantumEngine.SCF.scf_from_input(
        r -> nothing, inp, mol, build_basis(mol, inp.basis), QuantumEngine.IO.Logger(io, devnull)
    )
    @test isempty(take!(io))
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
    using QuantumEngine.Input: Restricted, Unrestricted, AutoReference, MethodSpec, HF
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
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
    using QuantumEngine.SCF: _packed_eri_bytes
    water = Fixtures.water()
    inp = mk(water; basis = "6-31g", scf_convergence = 1.0e-10)
    bs = build_basis(water, "6-31g")
    need = Int(_packed_eri_bytes(Float64, bs.nao))
    # The packed store fits at exactly its size, whatever the worker count.
    for w in (1, 4)
        s, _, log = run_input(inp; memory_limit_bytes = need, nworkers = w)
        @test occursin(w == 1 ? "scf: J/K path PackedJK\n" : "scf: J/K path PackedJK (serial; nworkers = 4 requested)\n", log)
        @test !occursin("DirectJK", log)
        @test s.n_alpha == 5
    end
    # One byte less selects the integral-direct path.
    sp, _, _ = run_input(inp; memory_limit_bytes = need)
    sd, _, log = run_input(inp; memory_limit_bytes = need - 1)
    @test occursin("scf: J/K path DirectJK", log)
    @test !occursin("PackedJK", log)
    @test abs(sd.energy - sp.energy) <= 1.0e-9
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

@testitem "input: unbuilt field and Hubbard" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: HubbardU, ONIOMSpec, MethodSpec, HF, AutoReference
    using StaticArrays: SVector
    h2 = Fixtures.h2()
    expect_section(() -> run_input(mk(h2; electric_field = SVector(0.0, 0.0, 0.01))), "04-scf §WithField")
    expect_section(() -> run_input(mk(h2; hubbard = [HubbardU("H", 0.1)])), "04-scf §WithHubbard")
    expect_section(() -> run_input(mk(h2; use_f12 = true)), "09-post-hf §F12")
    spec = MethodSpec(HF, AutoReference, (0, 0), 0.0)
    expect_section(() -> run_input(mk(h2; oniom = ONIOMSpec(spec, spec, [1], nothing, nothing))), "14-embedding §ONIOM")
end

# Every field of `InputFile` is read by the conversion, left to the driver, rejected as unbuilt, or
# has no owning specification section and is not read. A new field is in none and fails here.
@testitem "input: every InputFile field is classified" begin
    using QuantumEngine.Input: InputFile
    read_fields = (
        :atoms, :point_charges, :charge, :multiplicity, :basis, :method, :scf_convergence, :max_iterations,
        :conv_tol_density, :diis_reset_threshold, :damping, :smearing, :level_shift, :auto_stabilize,
        :robust_convergence, :use_ri_j, :use_ri_k, :aux_basis, :checkpoint, :load_checkpoint,
    )
    thrown_fields = (
        :diis_method, :electric_field, :hubbard, :solvation, :dispersion, :vdw_kernel, :compute_mode,
        :admm, :admm_basis, :use_ecp, :ecp_name, :use_dmft, :dmft_temperature, :dmft_n_freq, :dmft_n_bath,
        :dmft_u, :dmft_j, :lattice, :pbc, :pw_cutoff, :kpoints, :dos_k_grid, :dos_sigma, :kpath,
        :use_f12, :f12_gamma, :f12_model, :oniom,
    )
    driver_fields = (
        :product_atoms, :title, :run_mode, :grid_level, :ts_target_mode, :ts_trust_radius, :neb_k, :neb_images,
        :climbing_image, :temperature, :pressure, :symmetry_number, :nbo, :output, :verbosity, :export_molden,
        :export_cube, :export_wfx, :population, :constraints, :irc_step_size, :irc_max_points, :irc_direction,
        :tddft_states, :tddft_method, :compute_soc, :tddft_triplets, :fragments,
    )
    unowned_fields = (:zora,)
    sets = (read_fields, thrown_fields, driver_fields, unowned_fields)
    all_fields = Tuple(fieldnames(InputFile))
    @test isempty(setdiff(all_fields, Iterators.flatten(sets)))
    @test isempty(setdiff(Iterators.flatten(sets), all_fields))
    @test length(unique(collect(Iterators.flatten(sets)))) == sum(length, sets)
end
