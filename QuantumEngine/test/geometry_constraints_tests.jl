# The geometric constraints of `Geometry`: the constraint rows, the constrained step, the Newton
# restore and the constrained minimization of `RICOptimizer`, on the model evaluators of
# `GeometryModels` and on H2 with a self-consistent field.

@testmodule ConstraintCheck begin
    using QuantumEngine.Input: Input, FreezeAtom, FreezeBond, FreezeAngle, FreezeDihedral
    using QuantumEngine.Geometry: Constraint
    using QuantumEngine.System: Atom, Molecule

    export frozen, bond, angle, dihedral, as

    frozen(mol, a) = Constraint(Input.Constraint(FreezeAtom, (a, 0, 0, 0), nothing), mol)
    bond(mol, i, j, t = nothing) = Constraint(Input.Constraint(FreezeBond, (i, j, 0, 0), t), mol)
    angle(mol, i, j, k, t = nothing) = Constraint(Input.Constraint(FreezeAngle, (i, j, k, 0), t), mol)
    dihedral(mol, i, j, k, l, t = nothing) = Constraint(Input.Constraint(FreezeDihedral, (i, j, k, l), t), mol)

    """`mol` with its positions in precision `T`."""
    as(::Type{T}, mol) where {T} = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms])
end

@testitem "constraints: rows and residuals" setup = [Fixtures, ConstraintCheck] begin
    using QuantumEngine.Geometry: Geometry, constraint_rows!, Constraint, Primitive, Stretch, Bend, Torsion
    using QuantumEngine.Input: Input, FreezeBond, FreezeAtom
    C = ConstraintCheck
    for T in (Float64, Float32)
        mol = C.as(T, Fixtures.h2o2())
        X = Geometry._coordinates(mol)
        cs = [C.frozen(mol, 2), C.bond(mol, 1, 3, 1.9), C.angle(mol, 3, 1, 2), C.dihedral(mol, 3, 1, 2, 4, deg2rad(170.0))]
        Bc, r = zeros(T, 6, 12), zeros(T, 6)
        @test constraint_rows!(Bc, r, cs, X) === Bc
        # Three unit rows and the zero residual of the frozen atom at its own position.
        @test Bc[1:3, :] == T[k == c - 3 ? 1 : 0 for k in 1:3, c in 1:12]
        @test all(iszero, r[1:3])
        # The other rows are the B-matrix rows of their primitives (`_bmatrix_row!`, automatic
        # differentiation); a starting target leaves no residual. The torsion row is the same code; the
        # stretch and bend rows are closed forms of the same derivatives, each entry a few roundings
        # from the exact value in either form: within 16 eps of the row's largest entry.
        for (row, p) in ((4, Primitive(Stretch, 1, 3, 0, 0)), (5, Primitive(Bend, 3, 1, 2, 0)), (6, Primitive(Torsion, 3, 1, 2, 4)))
            B = zeros(T, 1, 12)
            Geometry._bmatrix_row!(B, 1, p, X)
            if p.kind === Torsion
                @test Bc[row, :] == B[1, :]
            else
                @test isapprox(Bc[row, :], B[1, :]; rtol = 0, atol = 16 * eps(T) * maximum(abs, B[1, :]), norm = v -> maximum(abs, v))
            end
        end
        @test r[4] ≈ Geometry._value(Primitive(Stretch, 1, 3, 0, 0), X) - T(1.9)
        @test iszero(r[5])
        # The dihedral residual is wrapped: −110° against 170° is 80°, not −280°.
        @test r[6] ≈ deg2rad(T(80))
        @test cs[3].target ≈ deg2rad(T(100)) && cs[1].position == mol.atoms[2].position
        @test_throws "geometry: the constraint rows of 6 rows over 4 atoms need Bc of 6 × 12 and r of 6, got 5 × 12 and 6" constraint_rows!(zeros(T, 5, 12), r, cs, X)
    end
    mol = Fixtures.h2o2()
    @test_throws "geometry: constraint atom 5 is outside the molecule of 4 atoms" Constraint(Input.Constraint(FreezeBond, (1, 5, 0, 0), nothing), mol)
    @test_throws "geometry: constraint atom 0 is outside the molecule of 4 atoms" Constraint(Input.Constraint(FreezeAtom, (0, 0, 0, 0), nothing), mol)
    @test_throws "geometry: a constraint names atom 2 twice" Constraint(Input.Constraint(FreezeBond, (2, 2, 0, 0), nothing), mol)
end

@testitem "constraints: rows are invariant to rigid motions" setup = [Fixtures, ConstraintCheck] begin
    using QuantumEngine.Geometry: Geometry, constraint_rows!
    C = ConstraintCheck
    mol = Fixtures.h2o2()
    X = Geometry._coordinates(mol)
    cs = [C.bond(mol, 1, 3), C.angle(mol, 3, 1, 2), C.dihedral(mol, 3, 1, 2, 4)]
    Bc, r = zeros(3, 12), zeros(3)
    constraint_rows!(Bc, r, cs, X)
    R = Geometry._rigid_motions!(zeros(12, 6), X)
    @test maximum(abs, Bc * R) <= 100 * eps() * maximum(abs, Bc) * maximum(abs, R)
end

@testitem "constrained step: kkt conditions" tags = [:checks] begin
    using LinearAlgebra: cond, I
    using Random: Xoshiro
    using QuantumEngine.Geometry: constrained_step!, constrained_step, ConstrainedStepWorkspace
    rng = Xoshiro(11)
    worst = Ref(0.0)
    for T in (Float64, Float32), (n, m) in ((9, 1), (9, 3), (36, 6), (36, 12))
        A = randn(rng, T, n, n)
        H = A * A' + T(n) * I
        g, C, r = randn(rng, T, n), randn(rng, T, m, n), randn(rng, T, m) / 10
        ws = ConstrainedStepWorkspace{T}(n, m)
        dx = zeros(T, n)
        @test constrained_step!(dx, ws, H, g, C, r) === dx
        @test constrained_step(H, g, C, r) == dx
        # Class (b): the KKT solution in BigFloat, within c κ(KKT) eps, c = 10 as in the step gate.
        K = [H C'; C zeros(T, m, m)]
        sol = BigFloat.(K) \ BigFloat.([-g; -r])
        κ = cond(Float64.(K))
        ref = T.(sol[1:n])
        λ = T.(sol[(n + 1):end])
        dev = maximum(abs, dx - ref) / maximum(abs, ref)
        worst[] = max(worst[], dev / (κ * eps(T)))
        @test dev <= 10 * κ * eps(T)
        # Feasibility and stationarity of the returned step.
        @test maximum(abs, C * dx + r) <= 10 * κ * eps(T) * maximum(abs, ref)
        @test maximum(abs, H * dx + g + C' * λ) <= 10 * κ * eps(T) * (maximum(abs, H) * maximum(abs, dx) + maximum(abs, g))
    end
    println("constrained step: largest deviation $(worst[]) κ eps")
end

@testitem "constrained step: errors" begin
    using LinearAlgebra: I
    using QuantumEngine.Geometry: constrained_step!, constrained_step, ConstrainedStepWorkspace
    @test constrained_step(Matrix(2.0I, 2, 2), [2.0, -4.0], [1.0 0.0], [0.5]) ≈ [-0.5, 2.0]
    H = Matrix(2.0I, 4, 4)
    C = [1.0 0 0 0; 2.0 0 0 0]
    @test_throws "geometry: the constrained step is singular: the constraints are dependent" constrained_step(H, ones(4), C, ones(2))
    @test_throws "geometry: the constrained step of the workspace is for n = 4 and m = 2" constrained_step!(zeros(3), ConstrainedStepWorkspace{Float64}(4, 2), H, ones(4), C, ones(2))
    @test_throws "geometry: the constrained step needs sizes of at least 0" ConstrainedStepWorkspace{Float64}(-1, 2)
    @test_throws "geometry: the constrained step needs 1344 bytes, above memory_limit_bytes = 1000" ConstrainedStepWorkspace{Float64}(10, 2; memory_limit_bytes = 1000)
end

@testitem "range space: matches the KKT step" setup = [Fixtures, ConstraintCheck] begin
    using QuantumEngine.IO: read_xyz
    using QuantumEngine.System: Molecule
    using QuantumEngine.Geometry: Geometry, constraint_rows!, constrained_step!, range_space_step!, ConstrainedStepWorkspace,
        RangeSpaceWorkspace, ModelHessianWorkspace, model_hessian!
    C = ConstraintCheck
    path = joinpath(pkgdir(QuantumEngine), "bench", "oracle_cases", "tetraglycine.xyz")
    tetraglycine = Molecule(only(open(io -> read_xyz(io; source = path), path)).atoms)
    # The constraints of the speed gate's `constraint_step` cells, with a frozen atom and a dihedral.
    cases = (
        (Fixtures.water(), m -> [C.bond(m, 1, 2), C.bond(m, 1, 3), C.angle(m, 2, 1, 3)]),
        (Fixtures.benzene(), m -> [[C.bond(m, i, mod1(i + 1, 6)) for i in 1:6]; [C.bond(m, i, i + 6) for i in 1:6]; C.frozen(m, 12); C.dihedral(m, 1, 2, 3, 4)]),
        (
            tetraglycine, m -> [
                C.bond(m, 1, 2), C.bond(m, 2, 3), C.bond(m, 3, 9), C.bond(m, 9, 10), C.bond(m, 10, 11), C.bond(m, 11, 16),
                C.bond(m, 16, 17), C.bond(m, 17, 18), C.bond(m, 18, 23), C.angle(m, 1, 2, 3), C.angle(m, 9, 10, 11),
                C.angle(m, 16, 17, 18), C.frozen(m, 30), C.dihedral(m, 1, 2, 3, 9),
            ],
        ),
    )
    for (mol, make) in cases
        cs = make(mol)
        X = Geometry._coordinates(mol)
        n, m = length(X), Geometry._row_count(cs)
        for k in eachindex(X)
            X[k] += 0.02 * sin(k)
        end
        Bc, r = zeros(m, n), zeros(m)
        constraint_rows!(Bc, r, cs, X)
        H = model_hessian!(zeros(n, n), ModelHessianWorkspace{Float64}(n ÷ 3), mol, Val(:lindh_simplified))
        Hinv = Geometry._spd_inverse!(zeros(n, n), H, "H")
        g = [0.01 * cos(k) for k in 1:n]
        ref = constrained_step!(zeros(n), ConstrainedStepWorkspace{Float64}(n, m), H, g, Bc, r)
        dx = zeros(n)
        @test range_space_step!(dx, RangeSpaceWorkspace{Float64}(n, m), Hinv, g, cs, Bc, r) === dx
        @test maximum(abs, dx - ref) <= 1.0e-10 * maximum(abs, ref)
    end
end

@testitem "range space: errors" setup = [Fixtures, ConstraintCheck] begin
    using LinearAlgebra: I
    using QuantumEngine.Geometry: Geometry, constraint_rows!, range_space_step!, RangeSpaceWorkspace
    C = ConstraintCheck
    mol = Fixtures.h2o2()
    X = Geometry._coordinates(mol)
    Hinv = Matrix(0.5I, 12, 12)
    # Dependent constraints: the same bond twice.
    cs = [C.bond(mol, 1, 2), C.bond(mol, 2, 1)]
    Bc, r = zeros(2, 12), zeros(2)
    constraint_rows!(Bc, r, cs, X)
    @test_throws "geometry: the constrained step is singular: the constraints are dependent" range_space_step!(zeros(12), RangeSpaceWorkspace{Float64}(12, 2), Hinv, ones(12), cs, Bc, r)
    @test_throws "geometry: the range-space step of the workspace is for n = 12 and m = 2" range_space_step!(zeros(11), RangeSpaceWorkspace{Float64}(12, 2), Hinv, ones(12), cs, Bc, r)
    @test_throws "and 1 constraint rows" range_space_step!(zeros(12), RangeSpaceWorkspace{Float64}(12, 2), Hinv, ones(12), cs[1:1], Bc, r)
    @test_throws "geometry: the range-space step needs sizes of at least 0" RangeSpaceWorkspace{Float64}(-1, 2)
    @test_throws "geometry: the range-space step needs 352 bytes, above memory_limit_bytes = 100" RangeSpaceWorkspace{Float64}(4, 2; memory_limit_bytes = 100)
    # The internal guards in front of the unchecked loops.
    @test_throws "geometry: a constraint names atom 2 twice" Geometry._row_columns!(zeros(Int, 12, 1), zeros(Int, 1), [Geometry.Constraint{Float64}(Geometry.FreezeAngle, (2, 1, 2, 0), 1.0, zero(cs[1].position))], 12)
    @test_throws "geometry: constraint atom 5 is outside the 4 atoms of the geometry" Geometry._row_columns!(zeros(Int, 12, 1), zeros(Int, 1), [Geometry.Constraint{Float64}(Geometry.FreezeBond, (1, 5, 0, 0), 1.0, zero(cs[1].position))], 12)
    @test_throws "geometry: the column lists of 2 rows do not match the 1 constraint rows" Geometry._row_columns!(zeros(Int, 12, 2), zeros(Int, 2), cs[1:1], 12)
    @test_throws "geometry: a constraint row or atom lies outside Bc of 2 × 12" Geometry._stretch_entries!(Bc, 3, 1, 2, X)
    @test_throws "geometry: a constraint row or atom lies outside Bc of 2 × 12" Geometry._bend_entries!(Bc, 1, 1, 2, 5, X)
    @test_throws "geometry: a product of H of 12 × 12 and g of 11 into u of 12" Geometry._matvec!(zeros(12), Hinv, ones(11))
    @test_throws "geometry: the Gram matrix of 2 × 2 does not match 3 entries" Geometry._cholesky_solve!(zeros(2, 2), ones(3), "the Gram matrix")
end

@testitem "constraints: restore" setup = [Fixtures, ConstraintCheck] begin
    using QuantumEngine.Geometry: Geometry, restore_constraints!, constraint_rows!, ConstraintWorkspace
    C = ConstraintCheck
    for T in (Float64, Float32)
        mol = C.as(T, Fixtures.h2o2())
        cs = [C.frozen(mol, 1), C.bond(mol, 2, 4, T(1.9)), C.angle(mol, 3, 1, 2, deg2rad(T(95))), C.dihedral(mol, 3, 1, 2, 4, deg2rad(T(120)))]
        ws = ConstraintWorkspace{T}(4, 6)
        X = Geometry._coordinates(mol)
        X0 = copy(X)
        @test restore_constraints!(X, cs, ws)
        constraint_rows!(ws.Bc, ws.r, cs, X)
        tol = 100 * eps(T)
        @test all(abs(ws.r[k]) <= tol * (1 + abs(X0[k, 1])) for k in 1:3)
        @test abs(ws.r[4]) <= tol * (1 + T(1.9)) && abs(ws.r[5]) <= tol * (1 + deg2rad(T(95))) && abs(ws.r[6]) <= tol * (1 + deg2rad(T(120)))
        @test maximum(abs, X[:, 1] - X0[:, 1]) <= tol
        @test !restore_constraints!(Geometry._coordinates(mol), cs, ws; maxiter = 0)
    end
    mol = Fixtures.h2o2()
    @test_throws "geometry: the constraint workspace is for 6 rows over 4 atoms, got 1 rows" restore_constraints!(Geometry._coordinates(mol), [C.bond(mol, 1, 2)], ConstraintWorkspace{Float64}(4, 6))
    # Dependent constraints: the same bond twice.
    @test_throws "geometry: the Gram matrix of the constraint rows is singular" restore_constraints!(
        Geometry._coordinates(mol), [C.bond(mol, 1, 2, 2.0), C.bond(mol, 2, 1, 2.0)], ConstraintWorkspace{Float64}(4, 2)
    )
end

@testitem "constraints: dihedral wrap" setup = [Fixtures, ConstraintCheck] begin
    using QuantumEngine.Geometry: Geometry, restore_constraints!, ConstraintWorkspace, Primitive, Torsion
    C = ConstraintCheck
    # A torsion at +179.9° (the chain of `h2o2(-179.9)`) held at −179.9°: the restore moves the atoms by
    # the 0.2° between them, not around the circle.
    # (The primitive's torsion has the opposite sign of the fixture's angle.)
    mol = Fixtures.h2o2(-179.9)
    X = Geometry._coordinates(mol)
    X0 = copy(X)
    c = C.dihedral(mol, 3, 1, 2, 4, deg2rad(-179.9))
    @test restore_constraints!(X, [c], ConstraintWorkspace{Float64}(4, 1))
    @test maximum(abs, X - X0) < 0.01
    p = Primitive(Torsion, 3, 1, 2, 4)
    @test abs(Geometry._difference(p, Geometry._value(p, X), deg2rad(-179.9))) <= 100 * eps() * (1 + deg2rad(179.9))
end

@testitem "constraints: angle and dihedral" tags = [:checks] setup = [Fixtures, GeometryModels, ConstraintCheck] begin
    using QuantumEngine.Geometry: Geometry, optimize, Primitive, Bend, Torsion
    C = ConstraintCheck
    # Morse pairs about the H2O2 chain: the O–O–H angle held at 95° and the torsion at −150° keep the
    # minimum away from the model's tetrahedron.
    for T in (Float64, Float32)
        model = GeometryModels.MorsePairs{T}(0.2, 1.0, 2.2)
        start = C.as(T, Fixtures.h2o2(130.0))
        cs = [C.angle(start, 3, 1, 2, deg2rad(T(95))), C.dihedral(start, 3, 1, 2, 4, deg2rad(T(-150)))]
        res = optimize(model, start; constraints = cs)
        @test res.converged
        tol = 100 * eps(T)
        @test abs(Geometry._value(Primitive(Bend, 3, 1, 2, 0), res.geometry) - deg2rad(T(95))) <= tol * (1 + deg2rad(T(95)))
        @test abs(Geometry._value(Primitive(Torsion, 3, 1, 2, 4), res.geometry) - deg2rad(T(-150))) <= tol * (1 + deg2rad(T(150)))
        @test issorted(res.energies[2:end]; rev = true)
    end
end

@testitem "constraints: frozen atoms" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using QuantumEngine.Geometry: optimize, OptimizationOptions, RICOptimizer
    C = ConstraintCheck
    De, a, re = 0.2, 1.0, 2.9
    # The bounds follow from `grad_tol = 1e-7` and the model's curvature 2 De a² = 0.4: a geometry
    # within about 1e-6 bohr and an energy within about 1e-12 Ha; the frozen atoms are held by the
    # restore, to 100 eps.
    tight = OptimizationOptions{Float64}(; grad_tol = 1.0e-7, rms_grad_tol = 1.0e-7, energy_tol = 1.0e-12, step_tol = 1.0e-5)
    model = GeometryModels.MorsePairs{Float64}(De, a, re)
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(re))
    X0 = hcat([a.position for a in mol.atoms]...)
    # One frozen atom: the rigid motions keep the internal minimum reachable.
    res = optimize(model, mol; constraints = [C.frozen(mol, 1)], options = tight)
    @test res.converged
    @test maximum(abs, res.geometry[:, 1] - X0[:, 1]) <= 1.0e-7
    @test all(abs.(RICCheck.distances(res.geometry) .- re) .<= 1.0e-6)
    # Two frozen atoms hold their distance: the minimum is that of a bond held at that distance.
    held = optimize(model, mol; constraints = [C.frozen(mol, 1), C.frozen(mol, 2)], options = tight)
    d12 = sqrt(sum(abs2, X0[:, 1] - X0[:, 2]))
    bonded = optimize(model, mol; constraints = [C.bond(mol, 1, 2, d12)], options = tight)
    @test held.converged && bonded.converged
    @test maximum(abs, held.geometry[:, 1:2] - X0[:, 1:2]) <= 1.0e-7
    @test abs(held.energy - bonded.energy) <= 1.0e-10
    # Three frozen atoms: all held, and the free atom at rest.
    three = optimize(model, mol; constraints = [C.frozen(mol, k) for k in 1:3], options = tight)
    @test three.converged
    @test maximum(abs, three.geometry[:, 1:3] - X0[:, 1:3]) <= 1.0e-7
    # One to three frozen atoms with a bond row: the KKT matrix stays nonsingular.
    for k in 1:3
        mixed = optimize(model, mol; constraints = [[C.frozen(mol, j) for j in 1:k]; C.bond(mol, 1, 4, 3.1)], options = tight)
        @test mixed.converged
        @test abs(sqrt(sum(abs2, mixed.geometry[:, 4] - mixed.geometry[:, 1])) - 3.1) <= 1.0e-6
    end
    # The converged geometry does not depend on the weight of the rigid motions (three frozen atoms
    # leave one minimum; one frozen atom leaves the rotations about it).
    heavy = optimize(model, mol; constraints = [C.frozen(mol, k) for k in 1:3], options = tight, optimizer = RICOptimizer{Float64}(; rigid_weight = 1.0))
    @test heavy.converged
    @test maximum(abs, heavy.geometry - three.geometry) <= 1.0e-6
    # Float32 on the same model, at the default criteria.
    mol32 = C.as(Float32, mol)
    r32 = optimize(GeometryModels.MorsePairs{Float32}(De, a, re), mol32; constraints = [C.frozen(mol32, 1)])
    @test r32.converged && maximum(abs, r32.geometry[:, 1] - Float32.(X0[:, 1])) <= 100 * eps(Float32) * (1 + maximum(abs, X0[:, 1]))
end

@testitem "constraints: generic" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using OffsetArrays: OffsetVector
    using QuantumEngine.System: Molecule
    using QuantumEngine.Geometry: optimize
    C = ConstraintCheck
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(2.9))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9)
    cs = [C.frozen(mol, 2), C.bond(mol, 1, 3, 3.1)]
    ref = optimize(model, mol; constraints = cs)
    for (m, c) in ((Molecule(OffsetVector(mol.atoms, -3:0)), OffsetVector(cs, 0:1)), (Molecule(view([mol.atoms; mol.atoms], 1:4)), view(cs, 1:2)))
        res = optimize(model, m; constraints = c)
        @test res.geometry == ref.geometry && res.energies == ref.energies
    end
end

@testitem "constraints: optimize errors" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using StaticArrays: SVector
    using QuantumEngine.Input: FreezeBond
    using QuantumEngine.Geometry: optimize, Constraint, RICOptimizer
    C = ConstraintCheck
    mol = RICCheck.carbons(Float64, RICCheck.triangle(2.9))
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9)
    far = Constraint{Float64}(FreezeBond, (1, 4, 0, 0), 2.9, zero(SVector{3, Float64}))
    @test_throws "geometry: constraint atom 4 is outside the molecule of 3 atoms" optimize(model, mol; constraints = [far])
    @test_throws "geometry: the Gram matrix of the constraint rows is singular" optimize(model, mol; constraints = [C.bond(mol, 1, 2, 3.0), C.bond(mol, 1, 2, 3.0)])
    @test_throws "geometry: rigid_weight must be positive, got 0.0" RICOptimizer{Float64}(; rigid_weight = 0)
end

@testitem "constraints: h2 frozen atom" tags = [:checks] setup = [ConstraintCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: optimize
    mol = Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])])
    res = optimize(Evaluator(HartreeFock(PackedJK()), "sto-3g"), mol; constraints = [ConstraintCheck.frozen(mol, 1)])
    r = res.geometry[3, 2] - res.geometry[3, 1]
    println("h2 frozen atom: r = $(r) bohr, E = $(res.energy), steps = $(res.steps), evaluations = $(res.evaluations)")
    @test res.converged
    @test maximum(abs, res.geometry[:, 1] - [0.0, 0.0, -0.8]) <= 1.0e-7
    @test abs(r - 1.346) <= 5.0e-3
    @test abs(res.energy + 1.117) <= 1.0e-3
end

@testitem "constraints: h2 bond 1.60" tags = [:checks] setup = [ConstraintCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: optimize
    mol = Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])])
    res = optimize(Evaluator(HartreeFock(PackedJK()), "sto-3g"), mol; constraints = [ConstraintCheck.bond(mol, 1, 2, 1.6)])
    r = sqrt(sum(abs2, res.geometry[:, 2] - res.geometry[:, 1]))
    println("h2 bond 1.60: r = $(r) bohr, E = $(res.energy), steps = $(res.steps), evaluations = $(res.evaluations)")
    @test res.converged
    @test abs(r - 1.6) <= 1.0e-6
end

@testitem "constraints: oracle" tags = [:checks] setup = [ConstraintCheck] begin
    using TOML
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.SCF: HartreeFock, PackedJK
    using QuantumEngine.Gradients: Evaluator
    using QuantumEngine.Geometry: Geometry, optimize, Primitive, Stretch, Bend, RICOptimizer, CartesianBFGS
    C = ConstraintCheck
    # The oracle's constrained RHF/STO-3G optimizations (the captures' inputs, atom indices 1-based
    # here). The oracle takes Cartesian BFGS steps and stops at a gradient norm near 2e-5;
    # QuantumEngine takes redundant-internal steps to its default criteria. The constrained minima
    # compare: the final energies (class (c): QuantumEngine minus the oracle measured −2.57e-10,
    # −1.06e-11 and −3.24e-10 Ha, the oracle printing 10 decimals; tolerance 5e-9) and the held
    # values to 1e-6.
    cases = TOML.parsefile(joinpath(pkgdir(QuantumEngine), "test", "oracle", "references.toml"))["case"]
    ev = Evaluator(HartreeFock(PackedJK()), "sto-3g")
    h2 = Molecule([Atom("H", [0.0, 0.0, -0.8]), Atom("H", [0.0, 0.0, 0.8])])
    water = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.7, 0.7] .* ANGSTROM_TO_BOHR), Atom("H", [0.0, -0.7, 0.7] .* ANGSTROM_TO_BOHR)])
    held(X, key) =
        key == "h2_freeze_atom_opt" ? maximum(abs, X[:, 1] - [0.0, 0.0, -0.8]) :
        key == "h2_freeze_bond_opt" ? abs(Geometry._value(Primitive(Stretch, 1, 2, 0, 0), X) - 1.6) :
        abs(Geometry._value(Primitive(Bend, 2, 1, 3, 0), X) - deg2rad(100.0))
    runs = (
        ("h2_freeze_atom_opt", h2, [C.frozen(h2, 1)]),
        ("h2_freeze_bond_opt", h2, [C.bond(h2, 1, 2, 1.6)]),
        ("water_freeze_angle_opt", water, [C.angle(water, 2, 1, 3, deg2rad(100.0))]),
    )
    for (key, mol, cs) in runs, opt in (RICOptimizer(), CartesianBFGS())
        res = optimize(ev, mol; constraints = cs, optimizer = opt)
        ΔE = res.energy - cases[key]["opt_energy"]
        println("constraints: oracle: $(key), $(nameof(typeof(opt))): QuantumEngine minus the oracle $(ΔE) Ha in $(res.steps) steps")
        @test res.converged
        @test abs(ΔE) <= 5.0e-9
        @test held(res.geometry, key) <= 1.0e-6
    end
end

@testitem "constraints: allocation-free" tags = [:checks] setup = [Fixtures, ConstraintCheck] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.Geometry: Geometry, constraint_rows!, constrained_step!, restore_constraints!, ConstrainedStepWorkspace, ConstraintWorkspace,
        range_space_step!, RangeSpaceWorkspace
    C = ConstraintCheck
    for T in (Float64, Float32)
        mol = C.as(T, Fixtures.h2o2())
        cs = [C.frozen(mol, 1), C.bond(mol, 2, 4), C.angle(mol, 3, 1, 2), C.dihedral(mol, 3, 1, 2, 4)]
        X = Geometry._coordinates(mol)
        ws = ConstraintWorkspace{T}(4, 6)
        qs = ConstrainedStepWorkspace{T}(12, 6)
        H = Matrix{T}(undef, 12, 12)
        for j in 1:12, i in 1:12
            H[i, j] = i == j ? T(2) : zero(T)
        end
        g, dx = ones(T, 12), zeros(T, 12)
        @test (@test_noalloc constraint_rows!(ws.Bc, ws.r, cs, X)) === ws.Bc
        @test (@test_noalloc restore_constraints!(X, cs, ws))
        @test (@test_noalloc constrained_step!(dx, qs, H, g, ws.Bc, ws.r)) === dx
        rs = RangeSpaceWorkspace{T}(12, 6)
        @test (@test_noalloc range_space_step!(dx, rs, H, g, cs, ws.Bc, ws.r)) === dx
        # The internals of the rows, the restore and the range-space step on their concrete signatures;
        # 18 coordinates take the BLAS product of the step.
        Bc, r = ws.Bc, ws.r
        @test_noalloc Geometry._rows_residuals!(Bc, r, cs, X)
        @test (@test_noalloc Geometry._stretch_entries!(Bc, 2, 2, 4, X)) isa T
        @test (@test_noalloc Geometry._bend_entries!(Bc, 3, 3, 1, 2, X)) isa T
        @test_noalloc Geometry._row_columns!(ws.cols, ws.ncol, cs, 12)
        @test (@test_noalloc Geometry._primitive_entries!(Bc, 5, Geometry.Primitive(Geometry.Torsion, 3, 1, 2, 4), X)) isa T
        @test (@test_noalloc Geometry._gram_solve!(ws, r)) === ws.λ
        A = Matrix{T}(undef, 2, 2)
        A[1, 1], A[2, 1], A[2, 2] = 2, 1, 2
        b = ones(T, 2)
        @test (@test_noalloc Geometry._cholesky_solve!(A, b, "a test matrix")) === b
        @test (@test_noalloc Geometry._matvec!(dx, H, g)) === dx
        G = ones(T, 3, 4)
        @test (@test_noalloc Geometry._project_gradient!(G, cs, ws, X)) === G
        H18 = Matrix{T}(undef, 18, 18)
        for j in 1:18, i in 1:18
            H18[i, j] = i == j ? T(2) : zero(T)
        end
        X6 = hcat(X, X[:, 1:2] .+ T(3))
        cs6 = [C.bond(mol, 2, 4)]
        Bc6, r6 = zeros(T, 1, 18), zeros(T, 1)
        constraint_rows!(Bc6, r6, cs6, X6)
        dx18 = zeros(T, 18)
        @test (@test_noalloc range_space_step!(dx18, RangeSpaceWorkspace{T}(18, 1), H18, ones(T, 18), cs6, Bc6, r6)) === dx18
    end
end

@testitem "constraints: internals are type-stable" tags = [:checks] setup = [Fixtures, ConstraintCheck] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.Geometry: Geometry, Constraint, ConstraintWorkspace, RICOptimizer, OptimizationOptions
    sigs = Any[]
    for T in (Float64, Float32)
        M, V, C = Matrix{T}, Vector{T}, Vector{Constraint{T}}
        mol = ConstraintCheck.as(T, Fixtures.water())
        ric = typeof(Geometry._bind(RICOptimizer{T}(), nothing, mol, OptimizationOptions{T}(), 2^31, [ConstraintCheck.bond(mol, 1, 2)]))
        append!(
            sigs, Any[
                (Geometry._rows_residuals!, (M, V, C, M)), (Geometry._stretch_entries!, (M, Int, Int, Int, M)),
                (Geometry._bend_entries!, (M, Int, Int, Int, Int, M)), (Geometry._check_entries, (M, Int, M, NTuple{3, Int})),
                (Geometry._row_columns!, (Matrix{Int}, Vector{Int}, C, Int)), (Geometry._matvec!, (V, M, V)),
                (Geometry._check_workspace, (Geometry.RangeSpaceWorkspace{T},)), (Geometry._gram_solve!, (ConstraintWorkspace{T}, V)),
                (Geometry._cholesky_solve!, (M, V, String)), (Geometry._project_gradient!, (M, C, ConstraintWorkspace{T}, M)),
                (Geometry.range_space_step!, (V, Geometry.RangeSpaceWorkspace{T}, M, V, C, M, V)),
                (Geometry._point, (M, Int)), (Geometry._check_entries, (M, Int, M, NTuple{2, Int})),
                (Geometry._primitive_entries!, (M, Int, Geometry.Primitive, M)), (Geometry._satisfied, (V, C, T)),
                (Geometry._check_constraints, (ConstraintWorkspace{T}, C, M)),
                (Geometry._constrained_internal_step!, (ric, M)),
            ]
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "constraints: topology change" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using QuantumEngine.Geometry: optimize
    # The three carbons of "ric: topology change", whose bonds break on the way to the model minimum
    # at 4.2 bohr, with the first atom frozen: the rebuilt optimizer keeps descending.
    X0 = [0.0 3.5 1.4286; 0.0 0.0 3.3042; 0.0 0.0 0.0]
    mol = RICCheck.carbons(Float64, X0)
    res = optimize(GeometryModels.MorsePairs{Float64}(0.2, 1.0, 4.2), mol; constraints = [ConstraintCheck.frozen(mol, 1)])
    @test res.converged
    @test maximum(abs, res.geometry[:, 1] - X0[:, 1]) <= 100 * eps() * (1 + maximum(abs, X0[:, 1]))
    @test issorted(res.energies; rev = true)
    @test all(abs.(RICCheck.distances(res.geometry) .- 4.2) .<= 1.0e-3)
end

@testitem "constraints: cartesian bfgs" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using QuantumEngine.Geometry: optimize, OptimizationOptions, CartesianBFGS
    C = ConstraintCheck
    re = 2.9
    # The tight criteria of "constraints: frozen atoms": geometries within about 1e-6 bohr, energies
    # within about 1e-12 Ha; both optimizers find the same constrained minimum.
    tight = OptimizationOptions{Float64}(; grad_tol = 1.0e-7, rms_grad_tol = 1.0e-7, energy_tol = 1.0e-12, step_tol = 1.0e-5)
    model = GeometryModels.MorsePairs{Float64}(0.2, 1.0, re)
    mol = RICCheck.carbons(Float64, RICCheck.tetrahedron(re))
    X0 = hcat([a.position for a in mol.atoms]...)
    for cs in ([C.frozen(mol, 1)], [C.frozen(mol, 1), C.bond(mol, 1, 4, 3.1)], [C.bond(mol, 1, 2, 3.2), C.angle(mol, 3, 1, 2, deg2rad(70.0))])
        res = optimize(model, mol; constraints = cs, options = tight, optimizer = CartesianBFGS())
        ric = optimize(model, mol; constraints = cs, options = tight)
        @test res.converged
        @test abs(res.energy - ric.energy) <= 1.0e-10
        @test issorted(res.energies; rev = true)
        cs[1].kind === C.FreezeAtom && @test maximum(abs, res.geometry[:, 1] - X0[:, 1]) <= 100 * eps() * (1 + maximum(abs, X0[:, 1]))
    end
    mol32 = C.as(Float32, mol)
    r32 = optimize(GeometryModels.MorsePairs{Float32}(0.2, 1.0, re), mol32; constraints = [C.frozen(mol32, 1)], optimizer = CartesianBFGS{Float32}())
    @test r32.converged && maximum(abs, r32.geometry[:, 1] - Float32.(X0[:, 1])) <= 100 * eps(Float32) * (1 + maximum(abs, X0[:, 1]))
end

@testitem "constraints: lbfgs refuses" setup = [GeometryModels, RICCheck, ConstraintCheck] begin
    using QuantumEngine.Geometry: optimize, CartesianLBFGS
    mol = RICCheck.carbons(Float64, RICCheck.triangle(2.9))
    @test_throws "geometry: CartesianLBFGS takes no constraints (it holds no Hessian to pose the constrained step with); use CartesianBFGS() or RICOptimizer()" optimize(
        GeometryModels.MorsePairs{Float64}(0.2, 1.0, 2.9), mol; constraints = [ConstraintCheck.frozen(mol, 1)], optimizer = CartesianLBFGS()
    )
end

@testitem "ric step!: constrained allocation-free" tags = [:checks] setup = [RICCheck, Fixtures, ConstraintCheck] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.Geometry: Geometry, RICOptimizer, OptimizationOptions, OptimizationState, step!
    for T in (Float64, Float32)
        mol = ConstraintCheck.as(T, Fixtures.water())
        X0 = Geometry._coordinates(mol)
        model = RICCheck.BufferedHarmonic(T(0.5), X0 .+ T(0.05) .* T[1 -1 0; 0 1 -1; 1 0 1])
        cs = [ConstraintCheck.bond(mol, 1, 2), ConstraintCheck.frozen(mol, 3)]
        opt = Geometry._bind(RICOptimizer{T}(), model, mol, OptimizationOptions{T}(), 2^31, cs)
        E, G = model(mol)
        copyto!(opt.g, G)
        state = OptimizationState(copy(X0), E, copy(G))
        @test (@test_noalloc step!(opt, state)) === :stepped
        @test (@test_noalloc Geometry._constrained_internal_step!(opt, state.X)) === nothing
    end
end
