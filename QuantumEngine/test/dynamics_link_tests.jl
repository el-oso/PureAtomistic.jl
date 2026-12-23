# The link between QuantumEngine's evaluators and PureAtomistic: units, the zero cell of a molecule,
# the copy of the molecule, the restart of the SCF along a run, and the errors.

@testitem "link: units" setup = [GeometryModels] begin
    using .GeometryModels: Harmonic, positions
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using QuantumEngine: Units
    import PureAtomistic
    PS = PureAtomistic.Systems
    @test PS.KB_EV_PER_K ≈ Units.BOLTZMANN_K / Units.ELEMENTARY_CHARGE rtol = 4 * eps()
    @test PS.AMU_IN_EV_FS2_PER_A2 ≈ Units.AMU_TO_KG / Units.ELEMENTARY_CHARGE * 1.0e10 rtol = 4 * eps()
    for T in (Float64, Float32)
        a = T(Units.BOHR_TO_ANGSTROM)
        h = T(Units.HARTREE_TO_EV)
        mol = Molecule([Atom("O", T[0, 0, 0.1]), Atom("H", T[0, 1.4, -0.9]), Atom("H", T[0.2, -1.5, -1])])
        n = 9
        K = T[i == j ? 1 : 1 / (2 + i + j) for i in 1:n, j in 1:n]
        model = Harmonic{T}(K, positions(T, mol) .+ T(0.1))
        E, G = model(mol)
        p = EvaluatorPotential(model, mol)
        sys = molecule_system(mol)
        @test sys isa PS.System{T}
        @test sys.positions ≈ positions(T, mol) .* a rtol = 8 * eps(T)
        @test sys.masses == [x.mass for x in mol.atoms]
        @test sys.species == [8, 1, 1]
        @test iszero(sys.velocities) && iszero(sys.cell)
        @test molecule_system(mol; masses = 1:3).masses == 1:3
        PureAtomistic.energy_forces!(p, sys.positions, sys.cell)
        @test p.result.energy ≈ E * h rtol = 8 * eps(T)
        # The positions go to Å and back, which moves each by a rounding error of its size.
        @test p.result.forces ≈ -G .* (h / a) rtol = 8 * eps(T)
        @test PureAtomistic.n_atoms(p) == 3
        @test iszero(PureAtomistic.cutoff(p))
        # Any axes of the positions and of the gradient.
        shifted(m) = ((E, G) = model(m); (E, view(hcat(G, G), :, 4:6)))
        q = EvaluatorPotential(shifted, mol)
        PureAtomistic.energy_forces!(q, view(hcat(sys.positions, sys.positions), :, 4:6), sys.cell)
        @test q.result.forces == p.result.forces
    end
end

@testitem "link: axes" setup = [GeometryModels] begin
    using .GeometryModels: Harmonic, positions
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using LinearAlgebra: I
    using OffsetArrays: OffsetArray
    import PureAtomistic
    atoms = [Atom("H", [0.0, 0.0, -0.7]), Atom("O", [0.0, 0.1, 0.7])]
    mol = Molecule(atoms)
    model = Harmonic{Float64}(Matrix(1.0I, 6, 6), zeros(3, 2))
    p = EvaluatorPotential(model, mol)
    sys = molecule_system(mol)
    PureAtomistic.energy_forces!(p, sys.positions, sys.cell)
    offmol = Molecule(OffsetArray(atoms, -3))
    q = EvaluatorPotential(m -> ((E, G) = model(m); (E, OffsetArray(G, 2, -5))), offmol)
    off = molecule_system(offmol; masses = OffsetArray([1.0, 16.0], 4))
    @test off.positions == sys.positions && off.masses == [1.0, 16.0] && off.species == [1, 8]
    PureAtomistic.energy_forces!(q, OffsetArray(sys.positions, 4, -7), sys.cell)
    @test q.result.energy == p.result.energy
    @test q.result.forces == p.result.forces
end

@testitem "link: no cell" setup = [Fixtures] begin
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using LinearAlgebra: I
    using Random: Xoshiro
    import PureAtomistic
    mol = Fixtures.h2()
    function run(cell)
        ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
        sys = molecule_system(mol)
        sys.cell .= cell
        sim = PureAtomistic.Simulation(sys, EvaluatorPotential(ev, mol), PureAtomistic.VelocityVerlet(0.5); rng = Xoshiro(1))
        PureAtomistic.run!(sim, 20)
        return sys.positions, sim.potential.result.energy
    end
    X, E = run(zeros(3, 3))
    Y, F = run(Matrix(1.0I, 3, 3))
    @test X == Y
    @test E == F
    @test X != molecule_system(mol).positions
end

# The SCF of a step starts from the density of the step before it.
@testitem "link: warm start" setup = [Fixtures] begin
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using Random: Xoshiro
    import PureAtomistic
    mol = Fixtures.water()
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
    sim = PureAtomistic.Simulation(molecule_system(mol), EvaluatorPotential(ev, mol), PureAtomistic.VelocityVerlet(0.5); rng = Xoshiro(1))
    cold = ev.iterations
    PureAtomistic.step!(sim)
    @test ev.iterations < cold
end

# The potential moves its own copy of the molecule, which keeps the charge, the multiplicity and the point
# charges, and the evaluator sees that copy. An evaluation that throws leaves the last result in place.
@testitem "link: molecule untouched" setup = [Fixtures] begin
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using StaticArrays: SVector
    import PureAtomistic
    charges = [PointCharge(0.5, SVector(0.0, 0.0, 9.0))]
    mol = Molecule(Fixtures.water().atoms; charge = 1, multiplicity = 2, point_charges = charges)
    atoms = copy(mol.atoms)
    seen = Any[]
    model(m) = (length(seen) == 2 && error("no energy"); push!(seen, m); (-1.0, fill(0.5, 3, 3)))
    p = EvaluatorPotential(model, mol)
    @test p.mol.atoms !== mol.atoms && p.mol.atoms == mol.atoms
    @test p.mol.point_charges !== charges && p.mol.point_charges == charges
    @test (p.mol.charge, p.mol.multiplicity) == (1, 2)
    sys = molecule_system(mol)
    PureAtomistic.energy_forces!(p, sys.positions .+ 1.0, sys.cell)
    PureAtomistic.energy_forces!(p, sys.positions .+ 2.0, sys.cell)
    @test mol.atoms == atoms && mol.point_charges === charges
    @test all(m -> m === p.mol, seen)
    @test p.mol.atoms != atoms
    E, F = p.result.energy, copy(p.result.forces)
    @test_throws "no energy" PureAtomistic.energy_forces!(p, sys.positions, sys.cell)
    @test p.result.energy == E && p.result.forces == F
end

@testitem "link: errors" setup = [Fixtures] begin
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    import PureAtomistic
    calls = Ref(0)
    zero_model(mol) = (calls[] += 1; (0.0, zeros(3, 2)))
    ghost = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H@", [0.0, 0.0, 1.0])])
    @test_throws "dynamics: atom 2 is a ghost" EvaluatorPotential(zero_model, ghost)
    @test_throws "dynamics: atom 2 is a ghost" molecule_system(ghost; masses = [1.0, 1.0])
    @test_throws "atom 2 is a ghost" molecule_system(ghost)
    @test_throws "dynamics: 2 masses for 3 atoms" molecule_system(Fixtures.water(); masses = [1.0, 1.0])
    p = EvaluatorPotential(zero_model, Fixtures.water())
    @test_throws "dynamics: positions have size (3, 2), expected (3, 3)" PureAtomistic.energy_forces!(p, zeros(3, 2), zeros(3, 3))
    @test iszero(calls[])
    @test_throws "dynamics: the evaluator returned a gradient of size (3, 2), expected (3, 3)" PureAtomistic.energy_forces!(p, zeros(3, 3), zeros(3, 3))
end

# The scan of the calls that the module sweep of `test/strict/check.jl` does not reach: a type
# constructor, and PureAtomistic's step with a QuantumEngine evaluator.
@testitem "link: scan of the constructor and the step" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Dynamics: EvaluatorPotential, molecule_system
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.SCF: HartreeFock, PackedJK, SCFOptions
    using Random: Xoshiro
    using StrictMode, StrictModeTest
    import PureAtomistic
    StrictMode.assert_enabled()
    for T in (Float64, Float32)
        mol = Molecule([Atom("H", T[0, 0, -0.7]), Atom("H", T[0, 0, 0.7])])
        ev = Evaluator(HartreeFock(PackedJK()), "sto-3g"; scf_options = SCFOptions{T}())
        sim = PureAtomistic.Simulation(molecule_system(mol), EvaluatorPotential(ev, mol), PureAtomistic.VelocityVerlet(0.5); rng = Xoshiro(1))
        for (f, sig) in ((EvaluatorPotential, (typeof(ev), typeof(mol))), (PureAtomistic.step!, (typeof(sim),)))
            fs = findings(f, sig; guarantees = (:typestable, :noboxing))
            @test length(fs) == 2 && all(x -> x.status === :pass, fs)
        end
    end
end

@testitem "TrimCheck: a molecular-dynamics step" tags = [:checks] begin
    using TrimCheck
    @validate(
        init = begin
            using QuantumEngine
            include(joinpath(pkgdir(QuantumEngine), "test", "trim_patches.jl"))
            using QuantumEngine, PureAtomistic, Random
            using QuantumEngine.Dynamics, QuantumEngine.Gradients
            using QuantumEngine.SCF: HartreeFock, JKPath
            const Mol = Molecule{Float64, Vector{Atom{Float64}}}
            const Ev = Evaluator{Float64, HartreeFock{JKPath{Float64}}}
            const Pot = EvaluatorPotential{Float64, Ev}
            const M = Matrix{Float64}
            const Sys = PureAtomistic.Systems.System{Float64, M, M, Vector{Float64}, Vector{Int}, M}
            const Sim = PureAtomistic.Simulation{Float64, Sys, Pot, PureAtomistic.VelocityVerlet, Nothing, Xoshiro, Nothing}
            new_potential(ev, mol) = EvaluatorPotential(ev, mol)
            new_system(mol) = molecule_system(mol)
            new_simulation(sys, p, vv, rng) = PureAtomistic.Simulation(sys, p, vv; rng)
        end,
        new_potential(Ev, Mol),
        new_system(Mol),
        PureAtomistic.energy_forces!(Pot, M, M),
        new_simulation(Sys, Pot, PureAtomistic.VelocityVerlet, Xoshiro),
        PureAtomistic.step!(Sim),
    )
end
