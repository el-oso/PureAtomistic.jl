# The post-Hartree–Fock methods of an input file: energies and log lines of `scf_from_input`, the MP2 gradient of
# `gradient_from_input` and `optimize_from_input`, and the refusals.

@testitem "post-hf input: energies" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, Unrestricted, RPA, BWS2, CCSD, CCSD_T, PBE0, SolvationSpec, PCM
    using QuantumEngine.Integrals: RIContext, PackedERI, MDEngine, PackedJKWorkspace, jk!
    using QuantumEngine.Correlation: frozen_core, ri_mo_integrals, drpa, bws2, ccsd, ccsd_t
    using LinearAlgebra: dot
    mol = Fixtures.water()
    spec(m) = MethodSpec(m, AutoReference, (0, 0), 0.0)
    # The value of the log line that starts with `label`.
    line(log, label) = parse(Float64, match(Regex("^" * replace(label, "(" => "\\(", ")" => "\\)", "+" => "\\+") * ": +(\\S+) Hartree\$", "m"), log)[1])
    bs = build_basis(mol, "sto-3g")
    ctx = RIContext(bs, build_basis(mol, "def2-universal-jkfit"))
    fc = frozen_core(mol)
    # The input runs a new workspace on the result it hands out: at most a few roundings apart; the log has 10 decimals.
    same(a, b) = isapprox(a, b; rtol = 8 * eps())
    printed(a, b) = abs(a - b) <= 0.5001e-10
    for (m, blocks, solvent) in ((RPA, (:ov,), false), (RPA, (:ov,), true), (BWS2, (:ov,), true), (CCSD, (:ov, :oo, :vv), false), (CCSD_T, (:ov, :oo, :vv), false))
        s, r, log = run_input(mk(mol; basis = "sto-3g", method = spec(m), scf_convergence = 1.0e-10, (solvent ? (; solvation = SolvationSpec(; model = PCM)) : (;))...))
        @test occursin("PTE scheme", log) == solvent
        mo = ri_mo_integrals(ctx, r.mo_coefficients[1], r.n_alpha, bs.nao - r.n_alpha; blocks, frozen = fc)
        @test same(s.energy, r.energy + s.correlation_energy)
        if m === RPA
            @test same(s.correlation_energy, drpa(r, mo; frozen = fc))
            @test printed(line(log, "  RPA Correlation"), s.correlation_energy) && printed(line(log, "  Total RPA Energy"), s.energy)
            # The Hartree–Fock energy of the orbitals from their own J and K.
            J, K = zeros(bs.nao, bs.nao), zeros(bs.nao, bs.nao)
            jk!((J,), (K,), PackedJKWorkspace(PackedERI(MDEngine(bs); memory_limit_bytes = 10^8)), (r.density[1],))
            P = r.density[1]
            E = r.energy_components.one_electron + dot(P, J) / 2 - dot(P, K) / 4 + r.energy_components.nuclear + r.energy_components.solvation
            @test iszero(r.energy_components.solvation) == !solvent
            # Class (c): the energy components belong to the last iteration's density, measured 4.3e-10 at `scf_convergence = 1e-10`.
            @test abs(line(log, "  Total EXX+RPA Energy") - E - s.correlation_energy) < 1.0e-8
        elseif m === BWS2
            e = bws2(r, mo; frozen = fc)
            @test same(s.correlation_energy, e.E_corr)
            @test printed(line(log, "  Standard MP2 Energy"), e.E_mp2) && printed(line(log, "  Standard BW2 Energy"), e.E_bw2)
            @test printed(line(log, "  Modified BWs2 Corr"), e.E_corr) && printed(line(log, "  Total BWs2 Energy"), s.energy)
        else
            cc = ccsd(r, mo; frozen = fc)
            t = ccsd_t(cc, r, mo; frozen = fc)
            @test same(s.correlation_energy, m === CCSD ? cc.E_corr : cc.E_corr + t)
            @test printed(line(log, "  CCSD Correlation"), cc.E_corr) && printed(line(log, "  Total CCSD Energy"), r.energy + cc.E_corr)
            @test occursin("(T)", log) == (m === CCSD_T)
            m === CCSD_T && @test printed(line(log, "  (T) Correction"), t) && printed(line(log, "  Total CCSD(T) Energy"), s.energy)
        end
    end
    # An open shell: the direct RPA and BW-s2 of an unrestricted run.
    oh = Fixtures.oh_radical()
    for m in (RPA, BWS2)
        s, _, _ = run_input(mk(oh; basis = "sto-3g", method = spec(m), max_iterations = 200))
        @test s.correlation_energy < 0 && s.nspin == 2
    end
end

# The energies an input adds to its run, called directly on two electrons: one pair, whose CCSD is full CI and whose triples vanish, so the restricted and
# unrestricted values agree and "CCSD(T)" adds nothing to "CCSD".
@testitem "post-hf input: two electrons" setup = [Fixtures] begin
    using QuantumEngine.Input: RPA, BWS2, CCSD, CCSD_T
    using QuantumEngine.IO: Logger
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, correlation_energy
    mol = Fixtures.h2()
    bs, aux = build_basis(mol, "sto-3g"), build_basis(mol, "def2-universal-jkfit")
    log = IOBuffer()
    energy(ref, kind) = correlation_energy(run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = SCFOptions(energy_tol = 1.0e-12)), kind, mol, bs, aux, Logger(log, log), 1, 2^30)
    for kind in (RPA, BWS2)
        # Class (c): two SCF runs.
        E = energy(RestrictedReference(), kind)
        @test E < 0 && abs(E - energy(UnrestrictedReference(), kind)) < 1.0e-11
    end
    E = energy(RestrictedReference(), CCSD)
    @test E < 0 && abs(E - energy(RestrictedReference(), CCSD_T)) < 1.0e-14
    text = String(take!(log))
    @test all(l -> occursin(l, text), ("  RPA Correlation:", "  Modified BWs2 Corr:", "  CCSD Correlation:", "  (T) Correction:"))
end

@testitem "post-hf input: refusals" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Input: MethodSpec, AutoReference, Unrestricted, RestrictedOpen, RPA, BWS2, CCSD, CCSD_T
    spec(m, r = AutoReference) = MethodSpec(m, r, (0, 0), 0.0)
    for m in (CCSD, CCSD_T)
        expect_section(() -> run_input(mk(Fixtures.h2(); basis = "sto-3g", method = spec(m, Unrestricted))), "22 coupled-cluster extensions")
        expect_section(() -> run_input(mk(Fixtures.oh_radical(); basis = "sto-3g", method = spec(m))), "22 coupled-cluster extensions")
    end
    for m in (RPA, BWS2, CCSD)
        @test_throws "which needs a restricted or unrestricted reference" run_input(mk(Fixtures.oh_radical(); basis = "sto-3g", method = spec(m, RestrictedOpen)))
        @test_throws "not defined with a Hubbard U or an electric field" run_input(mk(Fixtures.h2(); basis = "sto-3g", method = spec(m), electric_field = [0.0, 0.0, 0.01]))
    end
    @test_throws "needs integer occupations and not a smearing" run_input(mk(Fixtures.h2(); basis = "sto-3g", method = spec(BWS2), smearing = 1000.0))
    @test_throws "grid" run_input(mk(Fixtures.h2(); basis = "sto-3g", method = spec(RPA), grid_level = 9))
end

@testitem "post-hf input: mp2 gradient" setup = [Fixtures, InputRef] begin
    using QuantumEngine.Errors: NotImplemented
    using QuantumEngine.Gradients: gradient_from_input, Evaluator
    using QuantumEngine.Geometry: optimize_from_input
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using QuantumEngine.Correlation: MP2Evaluator
    using QuantumEngine.Units: HARTREE_TO_EV, BOHR_TO_ANGSTROM
    mktempdir() do dir
        file(name, text) = (p = joinpath(dir, name); write(p, text); p)
        geometry = "geometry angstrom\nO 0 0 0\nH 0.757 0 0.586\nH -0.757 0 0.586\nend\n"
        water = file("water.inp", "charge 0\nmultiplicity 1\n" * geometry * "basis sto-3g\nmethod mp2\nscf_convergence 1e-10\n")
        out = joinpath(dir, "forces.xyz")
        res = gradient_from_input(water; output = out)
        mol = QuantumEngine.Input.molecule(QuantumEngine.Input.parse_input(water).input)
        E, G = MP2Evaluator(Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(energy_tol = 1.0e-10)))(mol)
        # The same computation twice: measured 0.
        @test maximum(abs, res.total - G) < 1.0e-12
        @test any(!iszero, res.components.correlation)
        @test isapprox(res.total, sum(values(res.components)); atol = 1.0e-13)
        # The file read back: energy in eV and forces in eV/Å.
        lines = readlines(out)
        @test abs(parse(Float64, match(r"energy=(\S+)", lines[2])[1]) / HARTREE_TO_EV - E) < 1.0e-12
        f = parse.(Float64, split(lines[3])[5:7])
        @test maximum(abs, f .+ res.total[:, 1] .* (HARTREE_TO_EV / BOHR_TO_ANGSTROM)) < 1.0e-10

        h2 = file("h2.inp", "geometry angstrom\nH 0 0 0\nH 0 0 0.735\nend\nbasis 6-31g\nmethod mp2\nrun_mode opt\nscf_convergence 1e-9\n")
        r = optimize_from_input(h2)
        # Spec 09: the bond near 1.39 bohr.
        @test r.converged && abs(sqrt(sum(abs2, r.geometry[:, 1] - r.geometry[:, 2])) - 1.39) < 0.02
        log = read(joinpath(dir, "h2.log"), String)
        @test occursin("\nMethod:       RI-MP2 (on RHF)\n", log) && count("  The tables below hold the orbitals of the reference, without the correlation.\n", log) == 1
        # The orbital energies are those of the reference at the final geometry.
        mol = QuantumEngine.Geometry._with_positions(QuantumEngine.Input.molecule(QuantumEngine.Input.parse_input(h2).input), r.geometry)
        e = QuantumEngine.SCF.run_scf(QuantumEngine.SCF.RestrictedReference(), mol, QuantumEngine.Basis.build_basis(mol, "6-31g"), HartreeFock(PackedJK())).mo_energies[1]
        lines = split(log, '\n')
        first_row = findfirst(==("ORBITAL ENERGIES"), lines) + 5
        @test all(k -> abs(parse(Float64, split(lines[first_row + k - 1])[2]) - e[k]) <= 2.0e-6, eachindex(e))

        for word in ("ccsd", "bws2", "rpa")
            p = file("$word.inp", "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod $word\n")
            @test_throws "the gradient of method" gradient_from_input(p; output = out)
        end
        p = file("ump2.inp", "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod ump2\n")
        @test_throws NotImplemented gradient_from_input(p; output = out)
        # The starting guess is the input's.
        p = file("restart.inp", "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod mp2\nload_checkpoint true\n")
        @test_throws "names no checkpoint" gradient_from_input(p; output = out)
        # The jobs without an MP2 evaluator refuse the method before they run.
        p = file("jobs.inp", "geometry angstrom\nH 0 0 0\nH 0 0 0.75\nend\nbasis sto-3g\nmethod mp2\nrun md\n")
        @test_throws "only the gradient and the geometry optimization take method mp2" QuantumEngine.Dynamics.md_from_input(p; output = joinpath(dir, "md.log"))
        @test_throws "only the gradient and the geometry optimization take method mp2" QuantumEngine.Vibrations.ts_from_input(file("ts.inp", replace(read(p, String), "run md" => "run ts")); output = joinpath(dir, "ts.log"))
    end
end
