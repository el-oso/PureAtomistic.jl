# The simplified Lindh model Hessian of `Geometry`.

@testmodule HessianCheck begin
    export oracle_hessian

    """
        oracle_hessian(mol, R) -> Matrix{BigFloat}

    The oracle's `compute_lindh_hessian` (`src/optimization/lindh.rs:39-102`) evaluated in BigFloat
    for the positions of `mol` (bohr) and the covalent radii `R` (bohr, one per atom, the f64 values the
    oracle computes): `H_ij = −k d dᵀ / |d|²` with `k = 0.45 exp(−0.529177 (|d| − R_i − R_j))`, the
    diagonal blocks the negative sum of the off-diagonal ones, and 0.05 added to the diagonal.
    """
    function oracle_hessian(mol, R)
        atoms = mol.atoms
        n = length(atoms)
        pos = [BigFloat.(a.position) for a in atoms]
        H = zeros(BigFloat, 3n, 3n)
        k0, alpha = BigFloat(0.45), BigFloat(0.529177)
        for i in 1:n, j in (i + 1):n
            d = pos[i] - pos[j]
            d2 = sum(abs2, d)
            dist = max(sqrt(d2), BigFloat(1.0e-4))
            k = k0 * exp(-alpha * (dist - BigFloat(R[i]) - BigFloat(R[j])))
            for a in 1:3, b in 1:3
                v = -k * d[a] * d[b] / d2
                H[3 * (i - 1) + a, 3 * (j - 1) + b] = v
                H[3 * (j - 1) + b, 3 * (i - 1) + a] = v
            end
        end
        for i in 1:n, a in 1:3, b in 1:3
            H[3 * (i - 1) + a, 3 * (i - 1) + b] = -sum(H[3 * (i - 1) + a, 3 * (j - 1) + b] for j in 1:n if j != i; init = zero(BigFloat))
        end
        for c in 1:(3n)
            H[c, c] += BigFloat(0.05)
        end
        return H
    end
end

@testitem "lindh simplified: oracle formula" setup = [Fixtures, HessianCheck] begin
    using QuantumEngine.Geometry: Geometry, model_hessian
    # Class (b): each entry is a sum of a few products with one exponential; the bound is 4 eps natom²
    # times the largest entry. The measured ratio to the bound is printed.
    for mol in (Fixtures.water(), Fixtures.benzene())
        n = length(mol.atoms)
        R = [Geometry._covalent_radius(a.Z) for a in mol.atoms]
        Hb = HessianCheck.oracle_hessian(mol, R)
        H = model_hessian(mol, Val(:lindh_simplified))
        bound = 4 * eps() * n^2 * maximum(abs, Hb)
        worst = maximum(abs, H - Float64.(Hb))
        println("lindh simplified ($(n) atoms): max |H − H_big| = $(worst), bound = $(bound)")
        @test worst <= bound
    end
end

@testitem "lindh simplified: h2 by hand" setup = [Fixtures] begin
    using QuantumEngine.Geometry: model_hessian
    mol = Fixtures.h2()
    r = sqrt(sum(abs2, mol.atoms[1].position - mol.atoms[2].position))
    R = 0.31 / 0.529177210903
    k = 0.45 * exp(-0.529177 * (r - 2R))
    # H2 lies on z, so d dᵀ / |d|² = diag(0, 0, 1): the blocks are ±diag(0, 0, k) and 0.05 I is added.
    A = [0.05 0 0; 0 0.05 0; 0 0 k + 0.05]
    Z = [0.0 0 0; 0 0 0; 0 0 -k]
    @test model_hessian(mol, Val(:lindh_simplified)) ≈ [A Z; Z A] rtol = 8eps()
end

@testitem "lindh simplified: spd" setup = [Fixtures] begin
    using LinearAlgebra: cholesky, eigvals, isposdef
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: model_hessian
    for mol in (Fixtures.water(), Fixtures.h2o2(), Fixtures.benzene())
        H = model_hessian(mol, Val(:lindh_simplified))
        @test H == H'
        @test isposdef(H)
        # H = (positive semidefinite) + 0.05 I.
        @test minimum(eigvals(H)) >= 0.05 - 64 * eps() * maximum(abs, H)
    end
    # One atom: 0.5 I.
    @test model_hessian(Fixtures.h_atom(), Val(:lindh_simplified)) == [0.5 0 0; 0 0.5 0; 0 0 0.5]
    # Two coinciding atoms.
    twin = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])])
    @test_throws "geometry: atoms 1 and 2 coincide" model_hessian(twin, Val(:lindh_simplified))
end

@testitem "lindh simplified: shapes and radii" setup = [Fixtures] begin
    using QuantumEngine.Geometry: Geometry, ModelHessianWorkspace, model_hessian!
    mol = Fixtures.water()
    ws = ModelHessianWorkspace{Float64}(3)
    @test_throws "geometry: H must be 9 × 9 for 3 atoms, got 9 × 8" model_hessian!(zeros(9, 8), ws, mol, Val(:lindh_simplified))
    @test_throws "geometry: the workspace is for 2 atoms, the molecule has 3" model_hessian!(zeros(6, 6), ModelHessianWorkspace{Float64}(2), mol, Val(:lindh_simplified))
    # The radii of lindh.rs (Å): Z = 1, 2, 10, 20, 21 to 30, 31 to 35, 36, 37 to 48 and beyond.
    Å = 0.529177210903
    @test [Geometry._covalent_radius(Z) * Å for Z in (1, 2, 10, 20, 25, 33, 36, 40, 49, 92)] ≈ [0.31, 0.28, 0.58, 1.76, 1.35, 1.20, 1.16, 1.45, 1.5, 1.5] rtol = 4eps()
end

@testitem "lindh simplified: Float32 and generic" setup = [Fixtures] begin
    using OffsetArrays: OffsetVector
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: model_hessian
    mol = Fixtures.h2o2()
    H64 = model_hessian(mol, Val(:lindh_simplified))
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    H32 = model_hessian(mol32, Val(:lindh_simplified))
    @test H32 isa Matrix{Float32}
    println("lindh simplified Float32: max |ΔH| = $(maximum(abs, H32 - H64) / (eps(Float32) * maximum(abs, H64))) eps")
    @test maximum(abs, H32 - H64) <= 16 * eps(Float32) * maximum(abs, H64)
    # An offset vector of atoms and a view give `==` results.
    @test model_hessian(Molecule(OffsetVector(mol.atoms, -3:0)), Val(:lindh_simplified)) == H64
    @test model_hessian(Molecule(view([mol.atoms; mol.atoms], 1:4)), Val(:lindh_simplified)) == H64
end

@testitem "lindh simplified: memory budget" setup = [Fixtures] begin
    using QuantumEngine.Geometry: Geometry, ModelHessianWorkspace, model_hessian
    # The allocating form holds H (9 natom² entries) and the workspace (4 natom): 744 bytes for water.
    @test Geometry._model_hessian_bytes(Float64, 3) == 744
    @test Geometry._model_hessian_bytes(Float32, 3) == 372
    @test size(model_hessian(Fixtures.water(), Val(:lindh_simplified); memory_limit_bytes = 744)) == (9, 9)
    @test_throws "geometry: model_hessian needs 744 bytes, above memory_limit_bytes = 743" model_hessian(Fixtures.water(), Val(:lindh_simplified); memory_limit_bytes = 743)
    @test_throws "geometry: the workspace needs a number of atoms of at least 0, got -1" ModelHessianWorkspace{Float64}(-1)
end

@testitem "model_hessian!: allocation-free" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, ModelHessianWorkspace, model_hessian!
    using StrictModeTest: @test_noalloc
    for T in (Float64, Float32)
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in Fixtures.h2o2().atoms])
        ws = ModelHessianWorkspace{T}(4)
        H = zeros(T, 12, 12)
        @test (@test_noalloc model_hessian!(H, ws, mol, Val(:lindh_simplified))) === H
        @test isnothing(@test_noalloc Geometry._lindh_pair!(H, ws.X, ws.r, 1, 2))
    end
end

@testitem "model_hessian: StrictMode policy" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Geometry: Geometry, ModelHessianWorkspace, model_hessian, model_hessian!
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        M = Molecule{T, Vector{Atom{T}}}
        W = ModelHessianWorkspace{T}
        append!(
            sigs, [
                (model_hessian!, (Matrix{T}, W, M, Val{:lindh_simplified})),
                (model_hessian, (M, Val{:lindh_simplified})),
                (Geometry._lindh_pair!, (Matrix{T}, Matrix{T}, Vector{T}, Int, Int)),
                (Geometry._load!, (W, M)),
                (Geometry._model_hessian_bytes, (Type{T}, Int)),
            ]
        )
    end
    push!(sigs, (Geometry._covalent_radius, (Int,)))
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    noalloc = filter(s -> endswith(string(nameof(s[1])), "!"), sigs)
    @test all(f -> f.status === :pass, test_signatures(noalloc; guarantees = (:noalloc,)))
end
