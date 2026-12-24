# Runs whose plain iteration converges slowly: restarts from the density of a neighboring geometry, and
# cold starts of open-shell molecules. Each converges within the default 50 iterations.

@testitem "scf restart: water trajectory" setup = [Fixtures] begin
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions, GWHGuess
    using StaticArrays: SVector
    evaluator() = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-10), guess = GWHGuess())
    # The iterations of `nsteps` steps of velocity Verlet from rest and the last geometry, in atomic
    # units, 0.5 fs a step: 1 fs is 41.341373335 atomic units of time, 1 amu 1822.888486 electron masses.
    function trajectory(ev, atoms, nsteps)
        dt = 0.5 * 41.341373335
        f = [dt / (2 * 1822.888486 * a.mass) for a in atoms]
        V = [zeros(SVector{3, Float64}) for _ in atoms]
        _, G = ev(Molecule(copy(atoms)))
        iterations = Int[]
        for _ in 1:nsteps
            for (a, b) in enumerate(atoms)
                V[a] -= f[a] * SVector{3}(view(G, :, a))
                atoms[a] = Atom{Float64}(b.Z, b.symbol, b.position + dt * V[a], b.ghost, b.mass)
            end
            _, G = ev(Molecule(copy(atoms)))
            push!(iterations, ev.iterations)
            for a in eachindex(atoms)
                V[a] -= f[a] * SVector{3}(view(G, :, a))
            end
        end
        return iterations, atoms
    end
    warm, atoms = trajectory(evaluator(), Fixtures.water().atoms, 41)
    cold = evaluator()
    cold(Molecule(atoms))
    println("scf restart: water, warm iterations $(extrema(warm)), cold $(cold.iterations)")
    # A restart that went through the start-up schedule would first lose the density it was given.
    @test maximum(warm) <= cold.iterations - 3
end

@testitem "scf restart: OH" begin
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    oh(z) = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, z])]; multiplicity = 2)
    evaluator() = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions(; energy_tol = 1.0e-10))
    ev, cold = evaluator(), evaluator()
    ev(oh(2.1))
    E, _ = ev(oh(2.102))
    E0, _ = cold(oh(2.102))
    @test ev.iterations < cold.iterations
    @test E ≈ E0 atol = 1.0e-9
end

@testitem "scf cold start: slow open shells" begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions, UnrestrictedReference, run_scf
    # A bent H3, whose energy falls by more than 1% in many iterations, and CN, whose DIIS needs
    # coefficients above the limit of 4.
    h3 = Molecule([Atom("H", [1.9, -3.8, 1.9]), Atom("H", [0.0, 0.0, 0.0]), Atom("H", [-0.13, 2.7, 5.53])]; multiplicity = 2)
    cn = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, 2.211])]; multiplicity = 2)
    for (mol, basis) in ((h3, "sto-3g"), (cn, "6-31g"))
        r = run_scf(UnrestrictedReference(), mol, build_basis(mol, basis), HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-10))
        @test r.iterations < 50
        @test r.history[end].commutator < 1.0e-8
    end
end

# A restart in each reference, with and without damping: fewer iterations than from the default guess and
# the same energy.
@testitem "scf restart: references and damping" setup = [Fixtures] begin
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions, RestrictedReference, UnrestrictedReference, RestrictedOpenReference,
        DensityGuess, run_scf
    water = Fixtures.water().atoms
    stretched(x) = [Atom(a.symbol, x .* a.position) for a in water]
    for (ref, charge, multiplicity) in ((RestrictedReference(), 0, 1), (UnrestrictedReference(), 1, 2), (RestrictedOpenReference(), 1, 2)), damping in (0.0, 0.3)
        options = SCFOptions(; energy_tol = 1.0e-10, damping)
        function run(x, guess...)
            mol = Molecule(stretched(x); charge, multiplicity)
            return run_scf(ref, mol, build_basis(mol, "sto-3g"), HartreeFock(PackedJK()); options, (isempty(guess) ? (;) : (; guess = only(guess)))...)
        end
        r = run(1.0)
        given = DensityGuess(r.density, r.mo_coefficients, r.occupations)
        cold, warm = run(1.005), run(1.005, given)
        @test warm.iterations < cold.iterations
        @test warm.energy ≈ cold.energy atol = 1.0e-9
        # From its own density the run stops at the second iteration, the first that may converge.
        @test run(1.0, given).iterations == 2
    end
end

# DIIS near convergence acts in a cold start from the 25th iteration on: a run of at most 20 iterations
# converges or throws as it does without it.
@testitem "scf cold start: few iterations" setup = [Fixtures] begin
    using QuantumEngine: SCFNotConverged
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions, RestrictedReference, UnrestrictedReference, run_scf
    options = SCFOptions(; energy_tol = 1.0e-10, max_iterations = 20)
    water = Fixtures.water()
    @test run_scf(RestrictedReference(), water, build_basis(water, "sto-3g"), HartreeFock(PackedJK()); options).iterations <= 20
    cn = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("N", [0.0, 0.0, 2.211])]; multiplicity = 2)
    @test_throws "not converged after 20 iterations" run_scf(UnrestrictedReference(), cn, build_basis(cn, "6-31g"), HartreeFock(PackedJK()); options)
    @test_throws SCFNotConverged run_scf(UnrestrictedReference(), cn, build_basis(cn, "6-31g"), HartreeFock(PackedJK()); options)
end

@testitem "diis: coefficient limit" begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    for T in (Float64, Float32)
        # Two errors of an iteration that shrinks the error by ρ = 0.9 a step: the exact coefficients are
        # −ρ/(1 − ρ) = −9 and 1/(1 − ρ) = 10, whose magnitudes sum to 19.
        e = T[0 1; -1 0]
        filled() = (d = DIIS{T}(2, 6); push!(d, T[1 0; 0 1], e); push!(d, T[2 0; 0 2], T(0.9) .* e); d)
        F = zeros(T, 2, 2)
        @test !extrapolate!(F, filled())
        @test !extrapolate!(F, filled(), T(18))
        @test extrapolate!(F, filled(), T(20))
        @test F ≈ T[11 0; 0 11] rtol = 1.0e-3
    end
end

# A fall of the energy is progress, however large, and adds no damping; the same change upwards does.
@testitem "stabilizer: a fall does not trigger" begin
    using QuantumEngine.SCF: SCFOptions, Stabilizer, DIIS, stabilize!
    o = SCFOptions()
    d = (DIIS{Float64}(2, 6),)
    s = Stabilizer{Float64}()
    stabilize!(s, d, -1.2, -1.0, 6, o)
    @test (s.jumps, s.damping, s.shift) == (0, 0.0, 0.0)
    stabilize!(s, d, -1.0, -1.2, 6, o)
    @test (s.jumps, s.damping, s.shift) == (1, 0.15, 0.0)
    # What a trigger has added stays.
    stabilize!(s, d, -1.0, -1.0, 7, o)
    @test (s.jumps, s.damping, s.shift) == (1, 0.15, 0.0)
end
