# The analytic gradient of an SCF energy against a finite difference of that energy along one fixed
# direction, for the Kohn-Sham functionals of the gradient (6-31G* for water, 6-31G for O2, grid
# level 1). The Hartree-Fock and meta-GGA items using `DirFD` are in gradients_hf_tests.jl and
# gradients_mgga_tests.jl.

@testmodule DirFD begin
    using QuantumEngine
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: DensityGuess

    export direction, displaced, restart, fd_directional, report

    """
        direction(mol) -> Matrix{Float64}

    The unit direction in the `natom × 3` coordinate space along which the gradient is checked: every
    component is nonzero and of a different size and sign, so a wrong entry of any atom's gradient moves
    the projection `G · d`.
    """
    function direction(mol)
        d = [(isodd(a + k) ? 1.0 : -0.8) * (1 + 0.3 * sin(2.9 * (3 * (a - 1) + k))) for a in eachindex(mol.atoms), k in 1:3]
        return d ./ sqrt(sum(abs2, d))
    end

    "`mol` with the atoms moved by `s d` (bohr); the charge and multiplicity are kept."
    function displaced(mol, d, s)
        atoms = [Atom(x.symbol, x.position .+ s .* d[a, :]) for (a, x) in enumerate(mol.atoms)]
        return Molecule(atoms; charge = mol.charge, multiplicity = mol.multiplicity)
    end

    "The converged density, orbitals and occupations of `scf` as the starting guess of a nearby geometry."
    restart(scf) = DensityGuess(scf.density, scf.mo_coefficients, scf.occupations)

    """
        fd_directional(mol, G, scf, run, other; u = 1e-3, sigma = 1e-11) -> NamedTuple

    The projection `G · d` of the analytic gradient `G` (`natom × 3`) of `scf`, the converged run of
    `mol`, on `direction(mol)` against the 5-point difference `g5` of the SCF energy at `s = -2u, -u, u, 2u`
    along it. `run(mol, guess)` is the converged SCF result of a molecule from a starting guess; the
    four displaced runs start from the density of `scf`, and the one at `s = u` is repeated from the
    guess `other`. `worst = |G·d − g5|`; `trunc = |g5 − g3|` (`g3` the 3-point difference) estimates the
    truncation error of `g5` from above; `noise` is the error of `g5` that an energy error of
    `max(δE, sigma)` produces, `δE` being the energy difference between the two runs at `s = u`; and
    `ratio = worst / (2 (trunc + noise))`.
    """
    function fd_directional(mol, G, scf, run, other; u = 1.0e-3, sigma = 1.0e-11)
        d = direction(mol)
        g0 = restart(scf)
        es = [run(displaced(mol, d, j * u), g0).energy for j in (-2, -1, 1, 2)]
        δE = abs(es[3] - run(displaced(mol, d, u), other).energy)
        g3 = (es[3] - es[2]) / 2u
        g5 = (8 * (es[3] - es[2]) - (es[4] - es[1])) / 12u
        noise = sqrt(130.0) / 12u * max(δE, sigma)
        worst = abs(sum(G .* d) - g5)
        trunc = abs(g5 - g3)
        return (; worst, trunc, noise, ratio = worst / (2 * (trunc + noise)))
    end

    function report(label, r)
        println("gradient fd: $(label): |G·d − g5| = $(r.worst), |g5 − g3| = $(r.trunc), noise = $(r.noise), ratio = $(r.ratio)")
        return r
    end
end

@testitem "ks gradient: fd" setup = [Fixtures, TwoElectron, HFGrad, KSGrad, DirFD] begin
    using QuantumEngine.SCF: CoreGuess
    water = Fixtures.water()
    # PBE on the packed path at grid level 3, the level of the spec's 1e-5 bound; the others at level 1.
    for (name, path, level) in ((:pbe, :packed, 3), (:pbe0, :packed, 1), (:pbe, :rij, 1))
        grid = KSGrad.grid_level_spec(level)
        res, scf = KSGrad.ks_gradient(water, name, path; basis = "6-31g*", grid)
        run(m, guess) = KSGrad.run_ks(m, name, path; basis = "6-31g*", grid, guess)[1]
        r = DirFD.report("water $(name) $(path)", DirFD.fd_directional(water, permutedims(res.total), scf, run, CoreGuess()))
        @test r.ratio <= 1
        @test r.noise < 1.0e-7
        @test r.worst <= 1.0e-5
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end

# The O2 triplet is a Σ state without an orbital degeneracy, so the energy is smooth in the geometry on a
# coarse grid. `energy_tol = 1.2e-12`: the resolvable floor of Float64 at |E| = 142.6 is 1.013e-12.
@testitem "ks gradient: fd open shell" setup = [Fixtures, TwoElectron, HFGrad, KSGrad, DirFD] begin
    using QuantumEngine.SCF: SADGuess
    o2 = Fixtures.o2_triplet()
    grid = KSGrad.grid_level_spec(1)
    for name in (:pbe,)
        res, scf = KSGrad.ks_gradient(o2, name, :packed; basis = "6-31g", grid, energy_tol = 1.2e-12)
        run(m, guess) = KSGrad.run_ks(m, name, :packed; basis = "6-31g", grid, energy_tol = 1.2e-12, guess)[1]
        r = DirFD.report("O2 $(name) packed", DirFD.fd_directional(o2, permutedims(res.total), scf, run, SADGuess()))
        @test r.ratio <= 1
        @test r.noise < 1.0e-7
        @test r.worst <= 1.0e-5
        @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
    end
end

# The unrestricted RI-J path (the fitted Coulomb energy is the one differentiated).
@testitem "ks gradient: fd open shell ri-j" setup = [Fixtures, TwoElectron, HFGrad, KSGrad, DirFD] begin
    using QuantumEngine.SCF: SADGuess
    o2 = Fixtures.o2_triplet()
    grid = KSGrad.grid_level_spec(1)
    res, scf = KSGrad.ks_gradient(o2, :pbe, :rij; basis = "6-31g", grid, energy_tol = 1.2e-12)
    run(m, guess) = KSGrad.run_ks(m, :pbe, :rij; basis = "6-31g", grid, energy_tol = 1.2e-12, guess)[1]
    r = DirFD.report("O2 pbe rij", DirFD.fd_directional(o2, permutedims(res.total), scf, run, SADGuess()))
    @test r.ratio <= 1
    @test r.noise < 1.0e-7
    @test r.worst <= 1.0e-5
    @test maximum(abs, sum(res.total; dims = 2)) <= 1.0e-10
end
