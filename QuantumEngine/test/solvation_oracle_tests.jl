# The solvated energies and gradients against the oracle's captures (8871d5f1): its hard cavity, its
# self-interaction factor and its radii.

@testmodule SolvatedCaptures begin
    using QuantumEngine
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, WithSolvation, SolvationOptions, DensityGuess, DefaultGuess
    using QuantumEngine.Solvation: CavityOptions

    # The oracle's OH radical has its π hole along x, an extremum of the solvated energy by symmetry: the octahedral
    # grids give the energy a fourfold dependence on the direction of the hole about the bond, 9.8e-7 Ha deep, with
    # the minimum at 45°. The guess is the density of `r` turned about the bond (z) until the hole is along x, and
    # the iteration from it keeps that symmetry.
    function hole_along_x(r, bs)
        hole = r.density[1] - r.density[2]
        p = first(s for s in bs.shells if s.l == 1).ao_offset
        φ = atan(hole[p + 1, p + 2] < 0 ? -sqrt(hole[p + 2, p + 2]) : sqrt(hole[p + 2, p + 2]), sqrt(hole[p + 1, p + 1]))
        R = [Float64(i == j) for i in 1:(bs.nao), j in 1:(bs.nao)]
        for s in bs.shells
            s.l == 1 || continue
            x, y = s.ao_offset + 1, s.ao_offset + 2
            R[x, x] = R[y, y] = cos(φ)
            R[x, y], R[y, x] = sin(φ), -sin(φ)
        end
        return DensityGuess(map(D -> R * D * R', r.density), map(C -> R * C, r.mo_coefficients), r.occupations)
    end

    # The run of the molecule of capture `case` in 6-31G with `method`, in the oracle's default continuum but for `cavity`.
    function run_case(input::String, cavity = CavityOptions(); method = HartreeFock(PackedJK()), options = SCFOptions(energy_tol = 1.0e-10), guess = DefaultGuess())
        mol = QuantumEngine.Input.molecule(parse_inp(input).input)
        ref = mol.multiplicity == 1 ? RestrictedReference() : UnrestrictedReference()
        solvent = SolvationOptions(; model = :cpcm, epsilon = 78.39, cavity)
        return run_scf(ref, mol, build_basis(mol, "6-31g"), WithSolvation(method, solvent); options, guess)
    end
end

@testitem "solvation oracle: energies" setup = [OracleHarness, SolvatedCaptures] begin
    using QuantumEngine.Solvation: CavityOptions
    using QuantumEngine.SCF: SCFOptions, DefaultGuess
    # The oracle divides its SMD radii in Å by 0.529177249 Å per bohr (solvation/smd.rs:24).
    for (case, key, kw...) in (
            ("water_rhf_631g_pcm_1e10", "total_energy"),
            ("water_rhf_631g_pcm302_1e10", "total_energy", :cavity => CavityOptions(; order = 302, scale = 1.1)),
            ("oh_uhf_631g_pcm_1e10", "total_energy"),
            # The oracle's SMD radii, O 1.52 and H 1.20 Å, unscaled; the converged energy holds no surface term.
            ("water_rhf_631g_smd_1e10", "converged_energy", :cavity => CavityOptions(; radii = [1.52, 1.2, 1.2] ./ 0.529177249)),
        )
        s = Dict(kw)
        input = OracleHarness.case_input(case)
        plain = replace(input, r"^(solvation|solvent|epsilon|pcm_\w+) .*$"m => "")
        guess = DefaultGuess()
        if startswith(case, "oh")
            # Newton steps converge the run to its minimum, which lies below the oracle's extremum.
            low = SolvatedCaptures.run_case(plain; options = SCFOptions(energy_tol = 1.0e-10, newton_below = 1.0e-2))
            @test -1.1e-6 < low.energy - OracleHarness.reference(case, key) < -0.9e-6
            guess = SolvatedCaptures.hole_along_x(low, build_basis(QuantumEngine.Input.molecule(parse_inp(plain).input), "6-31g"))
        end
        r = SolvatedCaptures.run_case(plain, get(s, :cavity, CavityOptions()); guess)
        for (k, x) in ((key, r.energy), ("solvation_energy", r.energy_components.solvation))
            d = x - OracleHarness.reference(case, k)
            println("solvation oracle: $case $k: difference $d")
            @test abs(d) <= OracleHarness.tolerance(case, k)
        end
    end
end

@testitem "solvation oracle: pbe" tags = [:checks] setup = [OracleHarness, SolvatedCaptures] begin
    using QuantumEngine.SCF: KohnSham, PackedJK
    using QuantumEngine.DFT: resolve_functional, grid_level_spec
    case = "water_pbe_631g_pcm_1e10"
    pbe = KohnSham(resolve_functional(Val(:pbe), Float64), PackedJK(); grid = grid_level_spec(1))
    r = SolvatedCaptures.run_case(replace(OracleHarness.case_input(case), r"^(solvation|solvent|epsilon|pcm_\w+) .*$"m => ""); method = pbe)
    d = r.energy_components.solvation - OracleHarness.reference(case, "solvation_energy")
    println("solvation oracle: $case: total $(r.energy - OracleHarness.reference(case, "total_energy")), solvation $d")
    # The oracle drops AO values below 1e-15 on its grid, which moves its Kohn–Sham energies and densities.
    @test abs(r.energy - OracleHarness.reference(case, "total_energy")) <= 1.0e-5
    @test abs(d) <= 1.0e-5
end

@testitem "solvation oracle: gradients" setup = [SolvatedCaptures] begin
    using TOML
    using QuantumEngine.SCF: SCFOptions, SCFState, resume_scf, run_scf, DefaultGuess, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, WithSolvation, SolvationOptions
    using QuantumEngine.Gradients: gradient
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    # Class (c) pins, measured: an oracle density converged to 1e-10 in the energy moves the gradient at first order.
    # The largest differences are 2.4e-7 (water) and 1.3e-6 (OH) in the total, 1.3e-8 and 1.6e-7 in the solvation part.
    refs = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["gradient"]
    for (case, ref, pin, pin_solvent) in (("water_rhf_631g_pcm", RestrictedReference(), 5.0e-7, 1.0e-7), ("oh_uhf_631g_pcm", UnrestrictedReference(), 3.0e-6, 1.0e-6))
        t = refs[case]
        atoms = [Atom(String(f[1]), parse.(Float64, f[2:4]) .* ANGSTROM_TO_BOHR) for f in split.(split(strip(t["geometry"]), '\n'))]
        mol = Molecule(atoms; charge = t["charge"], multiplicity = t["multiplicity"])
        bs = build_basis(mol, t["basis"])
        method, guess = WithSolvation(HartreeFock(PackedJK()), SolvationOptions(; model = :cpcm)), DefaultGuess()
        if ref isa UnrestrictedReference
            low = run_scf(ref, mol, bs, method; options = SCFOptions(energy_tol = 1.0e-10, newton_below = 1.0e-2))
            guess = SolvatedCaptures.hole_along_x(low, bs)
        end
        st = SCFState(ref, mol, bs, method; options = SCFOptions(energy_tol = 1.0e-10), guess)
        scf = resume_scf(st)
        g = gradient(mol, bs, scf, st.builder)
        total, solvent = maximum(abs, vec(g.total) - t["gradient"]), maximum(abs, vec(g.components.solvation) - t["solvation_gradient"])
        println("solvation oracle: gradient $case: total $total, solvation $solvent, energy $(scf.energy - t["energy"])")
        @test total <= pin
        @test solvent <= pin_solvent
    end
end
