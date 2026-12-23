# The solvation lines of an input file: the parsers' `pcm_switching`, the run, its log and refusals, and the
# solvent in the gradient, optimization and band runs.

@testitem "solvation input: switching" begin
    using QuantumEngine.Input: PCM, HardCut, ISWIG, SMD, NoSolvation, switching_word, accepted_switchings
    h2 = "geometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n"
    spec(lines; kw...) = parse_inp(lines * h2; kw...).input.solvation
    @test (switching_word("ISWIG"), switching_word("none"), switching_word("swig")) == (ISWIG, HardCut, nothing)
    @test accepted_switchings() == ["none", "iswig"]
    @test spec("solvation pcm\n").switching === HardCut
    for lenient in (false, true)
        s = spec("pcm_switching iswig\nsolvation pcm\nepsilon 4.0\npcm_grid 50\n"; lenient)
        @test (s.model, s.switching, s.epsilon, s.grid_order) == (PCM, ISWIG, 4.0, 50)
        s = spec("solvation smd\npcm_switching iswig\nsolvent dcm\n"; lenient)
        @test (s.model, s.switching) == (SMD, ISWIG)
    end
    # A bad switching word does not hide that the file order gives another permittivity.
    p = parse_inp("epsilon 4\nsolvation pcm\npcm_switching swig\n" * h2; lenient = true)
    @test p.input.solvation.epsilon == 78.39
    @test sort([w.case for w in p.warnings]) == [:order_dependent, :unknown_value]
    @test_throws "unknown value `swig` for `pcm_switching`; accepted: none, iswig" spec("solvation pcm\npcm_switching swig\n")
    @test_throws "`pcm_switching` needs `solvation pcm`" spec("pcm_switching iswig\n")
    @test_throws "`pcm_switching` is given with `solvation none`" spec("solvation none\npcm_switching iswig\n")
    json(s) = parse_json("""{"unit": "bohr", "solvation": {$s}, "geometry": [{"symbol": "H", "position": [0, 0, -0.7]}, {"symbol": "H", "position": [0, 0, 0.7]}]}""")
    @test json("\"model\": \"pcm\", \"switching\": \"iswig\"").input.solvation.switching === ISWIG
    @test json("\"model\": \"smd\", \"switching\": \"iswig\"").input.solvation.switching === ISWIG
    @test_throws "unknown value `swig`" json("\"model\": \"pcm\", \"switching\": \"swig\"")
end

@testitem "solvation input: pcm" tags = [:checks] setup = [Fixtures, InputRef, SolvatedRuns] begin
    using .InputRef, .SolvatedRuns
    using QuantumEngine.Input: SolvationSpec, PCM, SASSurface, SMDSurface, ISWIG
    using QuantumEngine.SCF: RestrictedReference, SCFOptions
    water = Fixtures.water()
    input(; kw...) = mk(water; basis = "sto-3g", scf_convergence = 1.0e-10, solvation = SolvationSpec(; model = PCM, kw...))
    for (kw, options) in (
            ((;), pcm()),
            ((; epsilon = 4.0, radii_scaling = 1.1, grid_order = 50, switching = ISWIG), pcm(; epsilon = 4, scale = 1.1, order = 50, switching = :iswig)),
            ((; surface = SASSurface), pcm(; radii = :sas)),
        )
        s, r, log = run_input(input(; kw...))
        direct = solvated(RestrictedReference(), water, "sto-3g", options)
        @test s.energy == direct.energy
        @test r.energy_components.solvation == direct.energy_components.solvation != 0
        @test occursin("scf: C-PCM solvation, epsilon $(options.epsilon), $(options.cavity.order) points per sphere, switching $(options.cavity.switching)\n", log)
        # The oracle's line (runners/context.rs:49).
        @test occursin(r"^  Solv Energy:    {4,}-0\.\d{12} Hartree$"m, log)
    end
    # Without a model the run and its log have no solvent.
    s0, r0, log0 = run_input(mk(water; basis = "sto-3g", scf_convergence = 1.0e-10))
    @test r0.energy_components.solvation == 0 && !occursin("olv", log0)
    @test_throws "solvation: no cavity grid with 111 points per sphere" run_input(input(; grid_order = 111))
    @test_throws "solvation: epsilon must be above 1" run_input(input(; epsilon = 1.0))
    # The radii of the SMD model in water without its surface term.
    on_smd_radii, _, _ = run_input(input(; surface = SMDSurface))
    @test on_smd_radii.energy == solvated(RestrictedReference(), water, "sto-3g", pcm(; radii = :smd)).energy
end

@testitem "solvation input: smd" tags = [:checks] setup = [Fixtures, InputRef, SolvatedRuns] begin
    using .InputRef, .SolvatedRuns
    using QuantumEngine.Input: SolvationSpec, SMD, ISWIG, solvent_table
    using QuantumEngine.SCF: RestrictedReference, SolvationOptions
    using QuantumEngine.Solvation: CavityOptions, smd_surface_term
    water, solvents = Fixtures.water(), solvent_table()
    for (kw, options) in (
            ((;), SolvationOptions(; model = :smd)),
            (
                (; solvent = solvents["toluene"], epsilon = 2.5, custom_epsilon = true, grid_order = 50, switching = ISWIG, probe_radius = 0.9),
                SolvationOptions(; model = :smd, solvent = solvents["toluene"], epsilon = 2.5, cavity = CavityOptions(; order = 50, switching = :iswig), solvent_radius = 0.9),
            ),
        )
        s, r, log = run_input(mk(water; basis = "sto-3g", scf_convergence = 1.0e-10, solvation = SolvationSpec(; model = SMD, kw...)))
        @test s.energy == solvated(RestrictedReference(), water, "sto-3g", options).energy
        name, term = options.solvent.name, smd_surface_term(water, options.solvent; options.solvent_radius)
        @test occursin("scf: SMD solvation in $name, epsilon $(options.epsilon), $(options.cavity.order) points per sphere, switching $(options.cavity.switching)\n", log)
        # The oracle's layout (runners/context.rs:31-45).
        @test occursin("SMD Solvation Model Results (Solvent: $name)\n", log)
        total = r.energy_components.solvation
        for (label, E) in (("Electrostatic Energy (q·V/2):", total - term.energy), ("Non-electrostatic Energy (G_CDS):", term.energy), ("Solvation Term of the Energy:", total))
            line = only(l for l in split(log, '\n') if startswith(l, "  " * label))
            @test parse(Float64, match(r"(-?\d+\.\d{8}) Hartree", line)[1]) ≈ E atol = 6.0e-9
            @test parse(Float64, match(r"(-?\d+\.\d{4}) kcal/mol", line)[1]) ≈ E * HARTREE_TO_KCAL atol = 6.0e-5
        end
        @test count(l -> occursin(r"^  +[123]   [OH] +\d+\.\d{4} +-?\d+\.\d{4}$", l), split(log, '\n')) == 3
        @test !occursin("Solv Energy:", log) && !occursin("Warning", log)
    end
end

# The 2 Å that stand in for a radius the SMD paper and Bondi do not list are named once in the log.
@testitem "solvation input: smd default radius" tags = [:checks] setup = [Fixtures, InputRef, SMDReference] begin
    using .InputRef
    using QuantumEngine.Input: SolvationSpec, SMD, PCM, SMDSurface
    using QuantumEngine.Solvation: smd_has_radius
    # Beryllium hydride: Be is in no table, and its surface tension is 0.
    mol = Molecule([Atom("Be", zeros(3)), Atom("H", [0, 0, 2.5]), Atom("H", [0, 0, -2.5])])
    for solvation in (SolvationSpec(; model = SMD), SolvationSpec(; model = PCM, surface = SMDSurface))
        _, _, log = run_input(mk(mol; basis = "sto-3g", solvation))
        @test count("neither the SMD model nor Bondi has a radius for Be; the model's default of 2 Å is used", log) == 1
    end
    @test all(k -> smd_has_radius(QuantumEngine.Units.element(k).Z), first.(SMDReference.ROWS["radius"]))
    @test smd_has_radius(12) && !smd_has_radius(4)
end

@testitem "solvation input: gradient, optimization and band" tags = [:checks] setup = [Fixtures, FDHessian, SolvatedGradients] begin
    using .SolvatedGradients
    using QuantumEngine.Gradients: gradient_from_input
    using QuantumEngine.Geometry: optimize_from_input, optimize, neb_from_input
    mktempdir() do dir
        text(extra, z) = "basis sto-3g\nmethod rhf\nsolvation pcm\npcm_switching iswig\nscf_convergence 1e-9\n$(extra)geometry bohr\nH 0 0 -$z\nH 0 0 $z\nend\n"
        path = joinpath(dir, "h2.inp")
        write(path, text("", 0.75))
        mol = Molecule([Atom("H", [0, 0, -0.75]), Atom("H", [0, 0, 0.75])])
        ev = evaluator(options(; switching = :iswig); energy_tol = 1.0e-9)
        _, G = ev(mol)
        g = gradient_from_input(path; output = joinpath(dir, "h2.xyz"))
        @test g.total ≈ G atol = 1.0e-7
        @test maximum(abs, g.components.solvation) > 1.0e-6
        r = optimize_from_input(path)
        @test r.converged
        @test r.energy ≈ optimize(ev, mol).energy atol = 1.0e-7
        write(path, text("run_mode neb\nneb_images 3\n", 0.75) * "product_geometry bohr\nH 0 0 -0.8\nH 0 0 0.8\nend\n")
        band = neb_from_input(path)
        @test band.energies[1] ≈ ev(mol)[1] atol = 1.0e-7
    end
end

# The correlation energy in a solvent, the PTE scheme: the one of the solvated orbitals and orbital energies,
# added to the solvated energy. Only the energy: the gradient is refused.
@testitem "solvation input: correlation" tags = [:checks] setup = [Fixtures, InputRef, SolvatedRuns] begin
    using .InputRef, .SolvatedRuns
    using QuantumEngine.Input: SolvationSpec, PCM, MethodSpec, MP2, B2PLYP, AutoReference
    using QuantumEngine.SCF: RestrictedReference, correlation_energy, run_scf, HartreeFock, PackedJK
    using QuantumEngine.Gradients: gradient_from_input
    mol = Fixtures.water()
    s, r, log = run_input(mk(mol; basis = "sto-3g", scf_convergence = 1.0e-10, method = MethodSpec(MP2, AutoReference, (0, 0), 0.0), solvation = SolvationSpec(; model = PCM)))
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    solvent = solvated(RestrictedReference(), mol, "sto-3g", pcm())
    pt2 = correlation_energy(solvent, (1.0, 1.0), mol, bs, aux, 1)
    @test s.energy == solvent.energy + pt2
    @test s.correlation_energy == pt2
    @test occursin("correlation in the solvent by the PTE scheme", log)
    # The solvated orbitals give another correlation energy than those of the gas phase.
    gas = run_scf(RestrictedReference(), mol, bs, HartreeFock(PackedJK()); options = OPTIONS)
    @test abs(pt2 - correlation_energy(gas, (1.0, 1.0), mol, bs, aux, 1)) > 1.0e-6
    # A double hybrid and an unrestricted MP2 run on their solvated orbitals too.
    ion = Molecule(mol.atoms; charge = 1, multiplicity = 2)
    for (m, a) in ((B2PLYP, mol), (MP2, ion))
        input(; kw...) = mk(a; basis = "sto-3g", method = MethodSpec(m, AutoReference, (0, 0), 0.0), kw...)
        s, r, log = run_input(input(; solvation = SolvationSpec(; model = PCM)))
        sgas, = run_input(input())
        @test r.energy_components.solvation < -1.0e-3
        @test s.energy == r.energy + s.correlation_energy
        @test s.correlation_energy < 0 && abs(s.correlation_energy - sgas.correlation_energy) > 1.0e-6
        @test occursin("correlation in the solvent by the PTE scheme", log)
    end
    mktempdir() do dir
        path = joinpath(dir, "mp2.inp")
        write(path, "basis sto-3g\nmethod mp2\nsolvation pcm\ngeometry bohr\nH 0 0 -0.7\nH 0 0 0.7\nend\n")
        @test_throws "the MP2 gradient in a solvent is not built" gradient_from_input(path; output = joinpath(dir, "o.xyz"))
    end
end
