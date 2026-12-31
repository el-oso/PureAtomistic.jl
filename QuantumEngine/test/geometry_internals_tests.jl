# The redundant internal coordinates of `Geometry`: the primitives of a molecule, their B-matrix by
# automatic differentiation, its pseudo-inverse and the Newton back-transformation.

@testmodule InternalsCheck begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: ANGSTROM_TO_BOHR
    using QuantumEngine.Geometry: Geometry, Torsion, primitive_values!

    export oracle_primitives, hcn, central_difference_rows, values_at

    # The oracle's primitive generation for the stretches and bends (`generate_primitives`,
    # `src/optimization/redundant_internals.rs:147-212`), written out term by term: bond when
    # d < 1.30 (R_i + R_j) with the radii of H, C, N, O, F, S and Cl (Å, 1.0 Å otherwise) divided by
    # 0.529177210903; bends at the neighbors of each vertex, in the order of the stretch list, for
    # 20° < θ < 175°; all pairs when nothing was generated. Entries are `(kind, i, j, k)`.
    function oracle_primitives(mol)
        atoms = mol.atoms
        n = length(atoms)
        rad(Z) = (Z == 1 ? 0.31 : Z == 6 ? 0.76 : Z == 7 ? 0.71 : Z == 8 ? 0.66 : Z == 9 ? 0.57 : Z == 16 ? 1.05 : Z == 17 ? 1.02 : 1.0) / 0.529177210903
        prims = Tuple{Symbol, Int, Int, Int}[]
        for i in 1:n, j in (i + 1):n
            d = sqrt(sum(abs2, atoms[i].position - atoms[j].position))
            d < 1.3 * (rad(atoms[i].Z) + rad(atoms[j].Z)) && push!(prims, (:stretch, i, j, 0))
        end
        for j in 1:n
            nbrs = Int[]
            for (kind, a, b, _) in prims
                kind === :stretch || continue
                a == j && push!(nbrs, b)
                b == j && push!(nbrs, a)
            end
            for n1 in eachindex(nbrs), n2 in (n1 + 1):length(nbrs)
                i, k = nbrs[n1], nbrs[n2]
                u, v = atoms[i].position - atoms[j].position, atoms[k].position - atoms[j].position
                θ = rad2deg(acos(clamp(sum(u .* v) / (sqrt(sum(abs2, u)) * sqrt(sum(abs2, v))), -1.0, 1.0)))
                20.0 < θ < 175.0 && push!(prims, (:bend, i, j, k))
            end
        end
        if isempty(prims) && n > 1
            for i in 1:n, j in (i + 1):n
                push!(prims, (:stretch, i, j, 0))
            end
        end
        return prims
    end

    """H–C–N with the C–H and C≡N bonds of 1.06 and 1.15 Å and the H–C–N angle `angle` (degrees)."""
    function hcn(angle)
        θ = deg2rad(angle)
        r1, r2 = 1.06 * ANGSTROM_TO_BOHR, 1.15 * ANGSTROM_TO_BOHR
        return Molecule(
            [
                Atom("H", [0.0, 0.0, 0.0]),
                Atom("C", [0.0, 0.0, r1]),
                Atom("N", [r2 * sin(θ), 0.0, r1 - r2 * cos(θ)]),
            ]
        )
    end

    """The values of the primitives of `ri` at `X`."""
    values_at(ri, X) = primitive_values!(zeros(eltype(X), length(ri.primitives)), ri, X)

    """The B-matrix of `ri` at `X` by central differences with step `h`, torsion differences wrapped."""
    function central_difference_rows(ri, X, h)
        nq = length(ri.primitives)
        B = zeros(eltype(X), nq, 3 * size(X, 2))
        for a in axes(X, 2), k in 1:3
            Xp, Xm = copy(X), copy(X)
            Xp[k, a] += h
            Xm[k, a] -= h
            qp, qm = values_at(ri, Xp), values_at(ri, Xm)
            for (m, p) in enumerate(ri.primitives)
                B[m, 3 * (a - 1) + k] = Geometry._difference(p, qp[m], qm[m]) / (2h)
            end
        end
        return B
    end
end

@testitem "internals: primitives" setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, internals, Stretch, Bend, Torsion
    counts(ri) = Tuple(count(p -> p.kind === k, ri.primitives) for k in (Stretch, Bend, Torsion))
    @test counts(internals(Fixtures.water())) == (2, 1, 0)
    @test counts(internals(Fixtures.h2o2())) == (3, 2, 1)
    # Benzene: 6 C–C and 6 C–H bonds; at each C the three bends C–C–C, C–C–H, C–C–H; and for each of
    # the six C–C bonds 2 × 2 chains.
    bz = internals(Fixtures.benzene())
    @test counts(bz) == (12, 18, 24)
    @test bz.rank == 3 * 12 - 6
    # The primitives of water by hand: O is atom 1.
    ri = internals(Fixtures.water())
    @test [(p.kind, p.i, p.j, p.k) for p in ri.primitives] == [(Stretch, 1, 2, 0), (Stretch, 1, 3, 0), (Bend, 2, 1, 3)]
    # The values: the O–H distances and the H–O–H angle.
    mol = Fixtures.water()
    r = sqrt(sum(abs2, mol.atoms[1].position - mol.atoms[2].position))
    @test ri.q[1] ≈ r rtol = 4eps()
    @test ri.q[3] ≈ acos(sum((mol.atoms[2].position - mol.atoms[1].position) .* (mol.atoms[3].position - mol.atoms[1].position)) / r^2) rtol = 16eps()
    # Without torsions.
    @test counts(internals(Fixtures.h2o2(); torsions = false)) == (3, 2, 0)
    # A single atom has no primitive; two atoms a stretch; a molecule with no bond has every pair.
    @test isempty(internals(Fixtures.h_atom()).primitives)
    @test length(internals(Fixtures.h2()).primitives) == 1
    far3 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [8.0, 0.0, 0.0]), Atom("H", [0.0, 9.0, 0.0])])
    ri = internals(far3)
    @test counts(ri) == (3, 0, 0) && ri.rank == 3
    far2 = Molecule([Atom("He", [0.0, 0.0, 0.0]), Atom("He", [0.0, 0.0, 9.0])])
    @test length(internals(far2).primitives) == 1
    # The radii table (Å).
    radii = [Geometry._bond_radius(Z) for Z in (1, 6, 7, 8, 9, 16, 17, 2, 35)]
    @test radii .* 0.529177210903 ≈ [0.31, 0.76, 0.71, 0.66, 0.57, 1.05, 1.02, 1.0, 1.0] rtol = 4eps()
end

@testitem "internals: oracle set" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.Geometry: internals, Stretch
    # With `torsions = false` the primitives are the oracle's, in its order.
    for mol in (Fixtures.water(), Fixtures.benzene(), Fixtures.h2o2(), Fixtures.co2(170.0), InternalsCheck.hcn(150.0))
        ri = internals(mol; torsions = false)
        got = [(p.kind === Stretch ? :stretch : :bend, p.i, p.j, p.k) for p in ri.primitives]
        @test got == InternalsCheck.oracle_primitives(mol)
    end
end

@testitem "bmatrix: fd" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.Geometry: Geometry, internals, Stretch, Bend, Torsion
    # Each row against central differences of the primitive values at h = 1e-5 bohr: within
    # 2 (t + δ) of the Richardson pair (t = |g_h − g_2h|, δ = 4 eps max(|q|, 1) / h the rounding of the
    # values in the slope) and within 1e-8. Measured largest difference: 5.0e-11
    # (benzene).
    for mol in (Fixtures.h2o2(), Fixtures.benzene(), Fixtures.h2o2(150.0))
        ri = internals(mol)
        X = Geometry._coordinates(mol)
        h = 1.0e-5
        g1 = InternalsCheck.central_difference_rows(ri, X, h)
        g2 = InternalsCheck.central_difference_rows(ri, X, 2h)
        δ = 4 * eps() * max(maximum(abs, ri.q), 1) / h
        println("bmatrix fd ($(length(mol.atoms)) atoms): max |B − B_fd| = $(maximum(abs, ri.B - g1))")
        @test maximum(abs, ri.B - g1) <= 1.0e-8
        @test all(abs.(ri.B - g1) .<= 2 .* (abs.(g1 - g2) .+ δ))
        @test all(isfinite, ri.B)
    end
    @test Set(p.kind for p in internals(Fixtures.benzene()).primitives) == Set([Stretch, Bend, Torsion])
end

@testitem "bmatrix: invariance" setup = [Fixtures] begin
    using QuantumEngine.Geometry: internals
    # Each row sums to zero over the atoms for every axis: a translation changes no primitive.
    for mol in (Fixtures.water(), Fixtures.h2o2(), Fixtures.benzene())
        ri = internals(mol)
        for k in 1:3
            @test maximum(abs, sum(ri.B[:, k:3:end]; dims = 2)) <= 1.0e-12
        end
    end
end

@testitem "bmatrix: allocating form and shapes" setup = [Fixtures] begin
    using OffsetArrays: OffsetArray
    using QuantumEngine.Geometry: Geometry, internals, bmatrix, bmatrix!
    mol = Fixtures.h2o2()
    ri = internals(mol)
    B = bmatrix(ri, mol)
    @test B == ri.B && B !== ri.B
    # bmatrix! writes the rows at another geometry into `ri.B`; the allocating form leaves `ri` as it was.
    X = Geometry._coordinates(mol)
    X[1, 3] += 0.1
    bmatrix!(ri, X)
    @test ri.B != B
    @test bmatrix(ri, mol) == B
    @test_throws "geometry: X must be 3 × 4 for 4 atoms, got 3 × 3" bmatrix!(ri, X[:, 1:3])
    @test_throws "geometry: X must be 3 × 4 for 4 atoms, got 2 × 4" bmatrix!(ri, X[1:2, :])
    @test_throws "geometry: q must have 6 entries, got 5" Geometry.primitive_values!(zeros(5), ri, X)
    @test_throws ArgumentError bmatrix!(ri, OffsetArray(X, 0:2, 1:4))
end

@testitem "ginverse: pseudo-inverse" setup = [Fixtures] begin
    using LinearAlgebra: norm
    using QuantumEngine.Geometry: internals
    # G⁺ satisfies the Moore–Penrose conditions and B⁺ = Bᵀ G⁺ inverts B on the internal space:
    # B B⁺ B = B and B⁺ B B⁺ = B⁺, to 64 nq eps relative. Measured largest relative residual:
    # 2.9e-15 (benzene, nq = 54), against a bound of 7.7e-13.
    for mol in (Fixtures.water(), Fixtures.h2o2(), Fixtures.benzene())
        ri = internals(mol)
        G = ri.B * ri.B'
        e1 = norm(G * ri.Ginv * G - G) / norm(G)
        e2 = norm(ri.Ginv * G * ri.Ginv - ri.Ginv) / norm(ri.Ginv)
        e3 = norm(ri.B * ri.Binv * ri.B - ri.B) / norm(ri.B)
        e4 = norm(ri.Binv * ri.B * ri.Binv - ri.Binv) / norm(ri.Binv)
        println("ginverse ($(length(mol.atoms)) atoms): $((e1, e2, e3, e4))")
        nq = size(G, 1)
        @test max(e1, e2, e3, e4) <= 64 * nq * eps()
        @test norm(ri.Ginv - ri.Ginv') <= 64 * nq * eps() * norm(ri.Ginv)
    end
end


@testitem "ginverse: Cholesky inverse and eigen path" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using LinearAlgebra: Symmetric, eigvals, norm
    using QuantumEngine.Geometry: Geometry, internals
    # The pseudo-inverse of `ri.B` by the eigen path, in new matrices.
    function eigen_inverse(ri)
        Ginv = similar(ri.Ginv)
        Binv = similar(ri.Binv)
        rank = Geometry._pseudo_inverse!(Binv, Ginv, ri.B, ri.eig, false)
        return Ginv, Binv, rank
    end
    # A full-rank G (water; H2O2 with its torsion; a linear and a bent triatomic of two stretches) takes
    # the Cholesky inverse, which agrees with the eigen path to 64 nq eps relative to the larger norm.
    for (mol, torsions) in ((Fixtures.water(), true), (Fixtures.h2o2(), true), (Fixtures.co2(), false), (InternalsCheck.hcn(170.0), true))
        ri = internals(mol; torsions)
        nq = length(ri.primitives)
        @test ri.linear == (Geometry._collinear(Geometry._coordinates(mol)) && length(mol.atoms) > 1)
        @test nq <= 3length(mol.atoms) - (ri.linear ? 5 : 6)
        @test Geometry._cholesky_inverse!(similar(ri.Ginv), ri.B * ri.B')
        Ginv, Binv, rank = eigen_inverse(ri)
        @test rank == nq == ri.rank
        @test norm(ri.Ginv - Ginv) <= 64 * nq * eps() * norm(Ginv)
        @test norm(ri.Binv - Binv) <= 64 * nq * eps() * norm(Binv)
    end
    @test internals(Fixtures.co2(); torsions = false).linear
    @test !internals(Fixtures.water()).linear
    # In single precision the two paths agree to 64 nq eps(Float32).
    ri = internals(Molecule([Atom(a.symbol, Float32.(a.position)) for a in Fixtures.h2o2().atoms]))
    Ginv, Binv, rank = eigen_inverse(ri)
    @test rank == length(ri.primitives) == ri.rank
    @test norm(ri.Ginv - Ginv) <= 64 * rank * eps(Float32) * norm(Ginv)
    # A redundant set (benzene, with torsions) skips the attempt and equals the eigen path exactly.
    ri = internals(Fixtures.benzene())
    @test length(ri.primitives) > 3length(Fixtures.benzene().atoms) - 6
    Ginv, Binv, rank = eigen_inverse(ri)
    @test ri.Ginv == Ginv && ri.Binv == Binv && ri.rank == rank
    # A rank-deficient G (a repeated primitive row) and a near-singular one (smallest eigenvalue below
    # the 1e-7 cutoff) are rejected by the Cholesky path and give the eigen result exactly.
    for eps_row in (0.0, 1.0e-5)
        ri = internals(Fixtures.water())
        ri.B[3, :] .= ri.B[1, :] .+ eps_row .* ri.B[2, :]
        G = ri.B * ri.B'
        λ = eigvals(Symmetric(G))
        @test λ[1] < 1.0e-7 < λ[2]
        @test !Geometry._cholesky_inverse!(similar(ri.Ginv), G)
        Geometry.ginverse!(ri)
        Ginv, Binv, rank = eigen_inverse(ri)
        @test ri.Ginv == Ginv && ri.Binv == Binv && ri.rank == rank
        @test ri.rank == 2
    end
end

@testitem "ginverse: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, internals, ginverse!
    for T in (Float64, Float32), mol in (Fixtures.water(), Fixtures.benzene())
        ri = internals(Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms]))
        @test (@test_noalloc ginverse!(ri)) === ri
    end
    # The rejected-then-eigen branch (a repeated primitive row) is allocation-free too.
    for T in (Float64, Float32)
        ri = internals(Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.water().atoms]))
        ri.B[end, :] .= ri.B[1, :]
        @test (@test_noalloc ginverse!(ri)) === ri
        @test ri.rank == 2
    end
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        M = Matrix{T}
        append!(
            sigs, [
                (Geometry._cholesky_inverse!, (M, M)),
                (Geometry._pseudo_inverse!, (M, M, M, Geometry.EigenWorkspace{T}, Bool)),
                (Geometry._pseudo_inverse!, (M, M, M, Geometry.EigenWorkspace{T})),
                (Geometry._carve, (Memory{T}, Int, Int)),
                (Geometry._carve, (Memory{T}, Int, Int, Int)),
                (Geometry.RedundantInternals{T}, (Vector{Geometry.Primitive}, Int)),
                (Geometry._place_atoms!, (Molecule{T, Vector{Atom{T}}}, M)),
                (Geometry._transition_vector!, (Vector{T}, M, M)),
            ]
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end

@testitem "back transform: round trip" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.Geometry: Geometry, internals, back_transform!
    # A step of 0.05 on every primitive of a molecule whose primitives are independent (water: 3 of
    # 3; H2O2: 6 of 6) is reached to the tolerance.
    for mol in (Fixtures.water(), Fixtures.h2o2())
        ri = internals(mol)
        X = Geometry._coordinates(mol)
        X0 = copy(X)
        nq = length(ri.primitives)
        @test back_transform!(X, ri, fill(0.05, nq))
        d = InternalsCheck.values_at(ri, X) .- (ri.q .+ 0.05)
        println("back transform round trip ($(length(mol.atoms)) atoms): |q − q_target| = $(sqrt(sum(abs2, d)))")
        @test sqrt(sum(abs2, d)) < 1.0e-6
        @test X != X0
        # `ri` still describes the starting geometry.
        @test InternalsCheck.values_at(ri, X0) == ri.q
    end
    # With no iteration allowed a step that is not zero is not reached, and `X` is unchanged.
    mol = Fixtures.water()
    ri = internals(mol)
    X = Geometry._coordinates(mol)
    X0 = copy(X)
    @test !back_transform!(X, ri, fill(0.05, 3); maxiter = 0)
    @test X == X0
    @test back_transform!(X, ri, zeros(3); maxiter = 0)
    @test_throws "geometry: dq must have 3 entries, got 2" back_transform!(X, ri, zeros(2))
end

@testitem "back transform: dihedral wrap" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.Geometry: Geometry, internals, back_transform!, Torsion, Bend, Primitive
    # A torsion at ±179.9° stepped by 0.2° outward lands at ∓179.9°: the step is the short way round,
    # 0.2° of the torsion, not 359.8° back.
    for dihedral in (179.9, -179.9)
        mol = Fixtures.h2o2(dihedral)
        ri = internals(mol)
        t = findfirst(p -> p.kind === Torsion, ri.primitives)
        @test abs(ri.q[t]) > π - 0.01
        dq = zeros(length(ri.primitives))
        dq[t] = sign(ri.q[t]) * deg2rad(0.2)
        X = Geometry._coordinates(mol)
        X0 = copy(X)
        @test back_transform!(X, ri, dq)
        q = InternalsCheck.values_at(ri, X)
        # The torsion crossed ±π: its value changed sign, and the difference taken the short way is 0.2°.
        @test sign(q[t]) == -sign(ri.q[t])
        @test Geometry._difference(ri.primitives[t], q[t], ri.q[t]) ≈ dq[t] atol = 1.0e-6
        # The atoms moved by a fraction of a bohr, not by a full turn of the torsion.
        @test maximum(abs, X - X0) < 0.05
    end
    # The wrap of a difference into (−π, π].
    p = Primitive(Torsion, 1, 2, 3, 4)
    @test Geometry._difference(p, 3.0, -3.0) ≈ 6.0 - 2π
    @test Geometry._difference(p, -3.0, 3.0) ≈ -6.0 + 2π
    @test Geometry._difference(p, Float64(π), 0.0) == Float64(π)
    @test Geometry._difference(p, -Float64(π), 0.0) == Float64(π)
    @test Geometry._difference(Primitive(Bend, 1, 2, 3, 0), 3.0, -3.0) == 6.0
end

@testitem "internals: linear" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: internals
    # Bends below 175° span the internal space: no NaN anywhere.
    for mol in (Fixtures.co2(170.0), InternalsCheck.hcn(170.0))
        ri = internals(mol)
        @test length(ri.primitives) == 3 && ri.rank == 3
        @test all(isfinite, ri.q) && all(isfinite, ri.B) && all(isfinite, ri.Ginv) && all(isfinite, ri.Binv)
    end
    # At 179° and at 180° the bend is not a coordinate, the two stretches span 2 of the 3 (bent) or 4
    # (linear) degrees of freedom, and the build throws naming the rank and `CartesianBFGS()`.
    @test_throws "geometry: the 2 primitives span 2 of the 3 internal degrees of freedom; use CartesianBFGS() for this molecule" internals(Fixtures.co2(179.0))
    @test_throws "geometry: the 2 primitives span 2 of the 3 internal degrees of freedom; use CartesianBFGS()" internals(InternalsCheck.hcn(179.0))
    @test_throws "geometry: the 2 primitives span 2 of the 4 internal degrees of freedom; use CartesianBFGS()" internals(Fixtures.co2())
    @test_throws "span 2 of the 4 internal" internals(InternalsCheck.hcn(180.0))
    # Fragments with no bond between them leave their relative motion unspanned.
    two = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4]), Atom("H", [20.0, 0.0, 0.0]), Atom("H", [20.0, 0.0, 1.4])])
    @test_throws "geometry: the 2 primitives span 2 of the 6 internal degrees of freedom" internals(two)
    # Coincident atoms.
    @test_throws "geometry: atoms 1 and 2 coincide" internals(Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])]))
end

@testitem "internals: Float32" setup = [Fixtures, InternalsCheck] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, internals, back_transform!
    for mol in (Fixtures.water(), Fixtures.h2o2())
        mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
        r64, r32 = internals(mol), internals(mol32)
        @test r32 isa Geometry.RedundantInternals{Float32}
        @test [(p.kind, p.i, p.j, p.k, p.l) for p in r32.primitives] == [(p.kind, p.i, p.j, p.k, p.l) for p in r64.primitives]
        # Values and B-matrix agree with Float64 to 8 eps(Float32) of their scale. Measured: the
        # values differ by at most 0.46 and the B-matrix by at most 0.83 of eps(Float32).
        dq = maximum(abs, r32.q .- r64.q) / eps(Float32)
        dB = maximum(abs, r32.B .- r64.B) / eps(Float32)
        println("internals Float32 ($(length(mol.atoms)) atoms): max |Δq| = $(dq) eps, max |ΔB| = $(dB) eps")
        @test maximum(abs, r32.q .- r64.q) <= 8 * eps(Float32) * maximum(abs, r64.q)
        @test maximum(abs, r32.B .- r64.B) <= 8 * eps(Float32) * maximum(abs, r64.B)
        X = Geometry._coordinates(mol32)
        nq = length(r32.primitives)
        bound = 16 * eps(Float32) * maximum(abs, r32.q)
        @test back_transform!(X, r32, fill(0.05f0, nq); tol = bound)
        @test maximum(abs, InternalsCheck.values_at(r32, X) .- (r32.q .+ 0.05f0)) <= bound
    end
end

@testitem "internals: generic indexing" setup = [Fixtures] begin
    using OffsetArrays: OffsetVector
    using QuantumEngine.System: Molecule
    using QuantumEngine.Geometry: internals
    mol = Fixtures.h2o2()
    atoms = mol.atoms
    same(a, b) = a.primitives == b.primitives && a.q == b.q && a.B == b.B && a.Ginv == b.Ginv && a.Binv == b.Binv
    ref = internals(mol)
    # An offset vector of atoms and a view of a longer vector give the same internals.
    @test same(ref, internals(Molecule(OffsetVector(atoms, -3:0))))
    @test same(ref, internals(Molecule(view([atoms; atoms], 1:4))))
end

@testitem "internals: memory budget" setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, internals
    # The bytes of the arrays of a RedundantInternals are the formula's, for both precisions.
    for T in (Float64, Float32), mol in (Fixtures.water(), Fixtures.benzene())
        mol_T = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms])
        ri = internals(mol_T)
        arrays = Any[getfield(ri, f) for f in fieldnames(typeof(ri)) if getfield(ri, f) isa AbstractArray]
        append!(arrays, Any[getfield(ri.eig, f) for f in fieldnames(typeof(ri.eig)) if getfield(ri.eig, f) isa AbstractArray])
        @test Geometry._internals_bytes(T, length(ri.primitives), length(mol.atoms)) == sum(sizeof, arrays)
    end
    # Benzene: 54 primitives, 12 atoms, 184752 bytes in Float64.
    @test Geometry._internals_bytes(Float64, 54, 12) == 184752
    @test internals(Fixtures.benzene(); memory_limit_bytes = 184752).rank == 30
    @test_throws "geometry: internals needs 184752 bytes, above memory_limit_bytes = 184751" internals(Fixtures.benzene(); memory_limit_bytes = 184751)
    # The budget is judged before any array of that size exists.
    @test_throws ArgumentError internals(Fixtures.water(); memory_limit_bytes = 0)
end

@testitem "internals: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using StrictModeTest: @test_noalloc
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, internals, bmatrix!, primitive_values!, back_transform!
    for T in (Float64, Float32), m in (Fixtures.water(), Fixtures.benzene())
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in m.atoms])
        ri = internals(mol)
        X = Geometry._coordinates(mol)
        q = zeros(T, length(ri.primitives))
        @test (@test_noalloc primitive_values!(q, ri, X)) === q
        @test (@test_noalloc bmatrix!(ri, X)) === ri
        dq = fill(T(1.0e-3), length(ri.primitives))
        Xb = copy(X)
        @test (@test_noalloc back_transform!(Xb, ri, dq)) isa Bool
    end
end
