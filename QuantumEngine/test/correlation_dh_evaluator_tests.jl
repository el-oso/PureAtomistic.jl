# The double hybrids through `MP2Evaluator`: energy and geometry optimization, and the input files that are refused.

@testitem "dh evaluator: energy" setup = [Fixtures] tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator, double_hybrid_energy, frozen_core, ri_mo_integrals
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Gradients: Evaluator, mp2_energy_gradient
    using QuantumEngine.Integrals: RIContext
    using QuantumEngine.SCF: KohnSham, KohnShamWord, KOHN_SHAM_WORDS, PackedJK, RestrictedReference, UnrestrictedReference, SCFOptions, SolvationOptions, WithSolvation, run_scf
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.5])])
    options = SCFOptions(energy_tol = 1.0e-12, commutator_tol = 1.0e-9)
    # H2 has no same-spin energy; DSD-PBEP86, whose two fractions differ, runs on two molecules that have one, each with its reference.
    for (word, mol, basis) in (
            (:b2plyp, h2, "6-31g"), (:mpw2plyp, h2, "6-31g"), (:dsd_pbep86, Fixtures.water(), "sto-3g"), (:dsd_pbep86, Fixtures.nh3_cation(), "sto-3g"),
        )
        bs, aux = build_basis(mol, basis), build_basis(mol, "def2-universal-jkfit")
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        spec = resolve_functional(Val(word))
        method = KohnSham(spec, PackedJK(); grid = grid_level_spec(0))
        mev = MP2Evaluator(Evaluator(method, basis; scf_options = options))
        E, G = mev(mol)
        r = run_scf(ref, mol, bs, method; options)
        ctx, n = RIContext(bs, aux), (r.n_alpha, r.n_beta)
        mos = Tuple(ri_mo_integrals(ctx, C, n[s], bs.nao - n[s]; frozen = frozen_core(mol)) for (s, C) in enumerate(r.mo_coefficients))
        d = double_hybrid_energy(r, spec, length(mos) == 1 ? mos[1] : mos; frozen = frozen_core(mol))
        println("dh evaluator $(word): E − energy path $(E - d.E_total), force $(G[3, 1])")
        # Class (c): two SCF runs converged to 1e-9 in the commutator.
        @test abs(E - d.E_total) < 1.0e-10
        @test abs(mev.correlation_energy - d.E_pt2) < 1.0e-10
        @test d.E_pt2 < 0
    end
    pbe = Evaluator(KohnSham(resolve_functional(Val(:pbe)), PackedJK()), "sto-3g")
    @test_throws "correlation: the functional pbe has no PT2 term; an Evaluator gives its gradient" MP2Evaluator(pbe)
    index(word) = findfirst(==(Val(word)), KOHN_SHAM_WORDS)
    @test_throws "correlation: the functional pbe has no PT2 term; an Evaluator gives its gradient" MP2Evaluator(Evaluator(KohnShamWord(index(:pbe), PackedJK()), "sto-3g"))
    # The word of an input file gives what its functional gives, bare and in the wrapper of a solvent that is none; in a solvent it is refused.
    typed = MP2Evaluator(Evaluator(KohnSham(resolve_functional(Val(:b2plyp)), PackedJK(); grid = grid_level_spec(0)), "6-31g"; scf_options = options))(h2)
    method = KohnShamWord(index(:b2plyp), PackedJK(); grid = grid_level_spec(0))
    for m in (method, WithSolvation(method, SolvationOptions()))
        E, G = MP2Evaluator(Evaluator(m, "6-31g"; scf_options = options))(h2)
        println("dh evaluator word: ΔE $(E - typed[1]), max |ΔG| $(maximum(abs, G - typed[2]))")
        @test abs(E - typed[1]) < 1.0e-13
        @test maximum(abs, G - typed[2]) < 1.0e-12
    end
    @test_throws "the MP2 gradient in a solvent is not built" MP2Evaluator(Evaluator(WithSolvation(method, SolvationOptions(model = :cpcm)), "6-31g"))
end

@testitem "dh evaluator: input gradient" setup = [InputRef] tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Dispersion: d3_parameters, dispersion_energy
    using QuantumEngine.Gradients: Evaluator, gradient_from_input
    using QuantumEngine.SCF: KohnSham, PackedJK, RIJ, SCFOptions
    using QuantumEngine.Units: HARTREE_TO_EV, BOHR_TO_ANGSTROM
    mktempdir() do dir
        path, out = joinpath(dir, "run.inp"), joinpath(dir, "forces.xyz")
        # An unrestricted doublet on the exact path and a singlet on a fitted one with its D3(BJ) dispersion.
        for (geometry, multiplicity, word, extra) in (
                ("N 0 0 0\nH 0 0.8 0.65\nH 0.1 -0.75 0.6", 2, :dsd_pbep86, ""), ("H 0 0 0\nH 0 0 0.8", 1, :b2plyp, "density_fitting true\ndispersion true\n"),
            )
            write(path, "charge 0\nmultiplicity $(multiplicity)\ngeometry angstrom\n$(geometry)\nend\nbasis sto-3g\nmethod $(replace(string(word), "_" => "-"))\ngrid_level 0\nscf_convergence 1e-10\n$(extra)")
            res = gradient_from_input(path; output = out)
            inp = QuantumEngine.Input.parse_input(path).input
            mol = QuantumEngine.Input.molecule(inp)
            jk = isempty(extra) ? PackedJK() : RIJ(build_basis(mol, "def2-universal-jkfit"))
            method = KohnSham(resolve_functional(Val(word)), jk; grid = grid_level_spec(0))
            E, G = MP2Evaluator(Evaluator(method, "sto-3g"; dispersion = !isempty(extra), scf_options = SCFOptions(energy_tol = 1.0e-10)))(mol)
            println("dh input gradient $(word): max |G − evaluator| $(maximum(abs, res.total - G)), max |G| $(maximum(abs, G))")
            @test maximum(abs, res.total - G) < 1.0e-9
            @test any(!iszero, res.components.correlation)
            @test isapprox(res.total, sum(values(res.components)); atol = 1.0e-13)
            # The file read back: energy in eV and forces in eV/Å.
            lines = readlines(out)
            @test abs(parse(Float64, match(r"energy=(\S+)", lines[2])[1]) / HARTREE_TO_EV - E) < 1.0e-9
            # The energy of the input without a gradient, dispersion included: another path to the correlation energy.
            E_d = isempty(extra) ? 0.0 : dispersion_energy(d3_parameters(word, Float64), mol)
            @test isempty(extra) || (E_d < -1.0e-7 && any(!iszero, res.components.dispersion))
            energy = run_input(inp)[1].energy
            println("dh input gradient $(word): E − energy of the input $(E - energy)")
            @test abs(E - energy) < 1.0e-9
            forces = reduce(hcat, [parse.(Float64, split(l)[5:7]) for l in lines[3:end]])
            @test maximum(abs, forces .+ res.total .* (HARTREE_TO_EV / BOHR_TO_ANGSTROM)) < 1.0e-10
        end
    end
end

@testitem "dh evaluator: optimization" tags = [:checks] begin
    using QuantumEngine.Correlation: MP2Evaluator
    using QuantumEngine.DFT: grid_level_spec, resolve_functional
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: KohnSham, PackedJK, SCFOptions
    using QuantumEngine.Units: BOHR_TO_ANGSTROM
    mktempdir() do dir
        path = joinpath(dir, "h2.inp")
        write(path, "geometry angstrom\nH 0 0 0\nH 0 0 0.80\nend\nbasis 6-31g\nmethod b2plyp\ngrid_level 0\nrun_mode opt\nscf_convergence 1e-9\ndispersion true\n")
        r = optimize_from_input(path)
        R = sqrt(sum(abs2, r.geometry[:, 1] - r.geometry[:, 2]))
        println("dh optimization: $(r.converged), R = $(R) bohr")
        @test r.converged
        # A stationary point of the energy itself, not of the gradient the optimizer followed: with an analytic gradient within the optimizer's force
        # tolerance the energy at both sides is higher.
        mev = MP2Evaluator(Evaluator(KohnSham(resolve_functional(Val(:b2plyp)), PackedJK(); grid = grid_level_spec(0)), "6-31g"; dispersion = true, scf_options = SCFOptions(energy_tol = 1.0e-11)))
        h = 0.02
        # The total and the correlation energy at the three distances.
        points = [(mev(Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, x])]))[1], mev.correlation_energy) for x in (R - h, R, R + h)]
        # The vertex of the parabola through three energies.
        vertex(e) = h * (e[1] - e[3]) / (2 * (e[1] - 2 * e[2] + e[3]))
        total, scf = vertex(first.(points)), vertex([p[1] - p[2] for p in points])
        println("dh optimization: vertex of the energy at R + $(total), of its Kohn–Sham part at R + $(scf)")
        # The energy the run reports, its D3(BJ) dispersion included, is that of the evaluator.
        @test abs(r.energy - points[2][1]) < 1.0e-8
        @test points[1][1] > points[2][1] < points[3][1]
        # Measured 2.2e-4, the cubic term of the energy; a gradient without the PT2 part would stop at the other vertex.
        @test abs(total) < 5.0e-4 < abs(scf) / 2
        # The trajectory read back ends at the result.
        lines = readlines(joinpath(dir, "h2.xyz"))
        last_frame = reduce(hcat, [parse.(Float64, split(l)[2:4]) for l in lines[(end - 1):end]])
        @test maximum(abs, last_frame ./ BOHR_TO_ANGSTROM - r.geometry) < 1.0e-6
        @test filesize(joinpath(dir, "h2.log")) > 0
    end
end

@testitem "dh evaluator: refusals" setup = [Fixtures, InputRef] tags = [:checks] begin
    using QuantumEngine.Dynamics: md_from_input
    using QuantumEngine.Geometry: neb_from_input, optimize_from_input
    using QuantumEngine.Gradients: _check_gradient_input, gradient_from_input
    using QuantumEngine.Input: B2PLYP, MethodSpec, RestrictedOpen, Unrestricted
    using QuantumEngine.Vibrations: freq_from_input, irc_from_input, ts_from_input
    text = "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod b2plyp\nmax_iterations 1\n"
    # One iteration cannot converge, so a refusal after the SCF would show as `SCFNotConverged`.
    mktempdir() do dir
        path, out = joinpath(dir, "h2.inp"), joinpath(dir, "out")
        for (extra, message) in (
                ("solvation pcm\n", "the MP2 gradient in a solvent is not built"),
                ("smearing 1000\n", "needs integer occupations and not a smearing"),
                ("electric_field 0 0 0.01\n", "not defined with a Hubbard U or an electric field"),
                ("vdw_kernel d3\n", "the van der Waals kernel d3 is requested"),
            )
            write(path, text * extra)
            @test_throws message gradient_from_input(path; output = out)
            @test_throws message optimize_from_input(path; output = joinpath(dir, "opt.log"))
        end
        # The jobs whose evaluator is not one of a correlated method.
        only_two = "of the jobs of an input file only the gradient and the geometry optimization take method b2plyp"
        product = "product_geometry angstrom\nH 0 0 0\nH 0 0 0.9\nend\n"
        for (job, run, extra) in (("neb", neb_from_input, product), ("ts", ts_from_input, ""), ("irc", irc_from_input, ""), ("freq", freq_from_input, ""), ("optfreq", freq_from_input, ""), ("md", md_from_input, ""))
            write(path, text * extra * "run $(job)\n")
            @test_throws only_two run(path; output = joinpath(dir, "$(job).log"))
        end
        @test !isfile(out)
    end
    # References that no method word of an input file asks for together with a double hybrid.
    h2 = Fixtures.h2()
    singlet = mk(h2; basis = "sto-3g", method = MethodSpec(B2PLYP, Unrestricted, (0, 0), 0.0))
    @test_throws "the MP2 gradient of a singlet takes the restricted reference" _check_gradient_input(singlet, h2, build_basis(h2, "sto-3g"))
    mol = Fixtures.oh_radical()
    inp = mk(mol; basis = "sto-3g", method = MethodSpec(B2PLYP, RestrictedOpen, (0, 0), 0.0))
    @test_throws "which needs a restricted or unrestricted reference" _check_gradient_input(inp, mol, build_basis(mol, "sto-3g"))
end
