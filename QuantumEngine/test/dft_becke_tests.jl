# The Becke partition of `DFT`: partition of unity, nuclear derivative, special geometries.

@testmodule BeckeCheck begin
    using Random: Xoshiro
    using QuantumEngine: Atom, Molecule

    # `n` uniform random points in the box of the nuclei grown by 4 bohr, as a 3 × n matrix.
    function random_points(mol, n, seed)
        P = reduce(hcat, a.position for a in mol.atoms)
        lo = vec(minimum(P; dims = 2)) .- 4
        hi = vec(maximum(P; dims = 2)) .+ 4
        return lo .+ (hi .- lo) .* rand(Xoshiro(seed), 3, n)
    end

    # `mol` with coordinate `c` of atom `D` moved by `s`.
    function moved(mol, D, c, s)
        atoms = [
            Atom(a.symbol, i == D ? a.position + s * [c == 1, c == 2, c == 3] : a.position)
                for (i, a) in enumerate(mol.atoms)
        ]
        return Molecule(atoms)
    end
end

@testitem "becke: partition of unity" setup = [Fixtures, BeckeCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!
    for mol in (Fixtures.water(), Fixtures.benzene()), (smoothing, adjust) in ((3, true), (3, false), (1, true))
        X = BeckeCheck.random_points(mol, 1000, 1)
        w = zeros(length(mol.atoms), 1000)
        @test becke_weights!(w, mol, X, BeckeWorkspace(mol); smoothing, size_adjust = adjust) === w
        # Measured largest |Σ_A w_A − 1| over both molecules and options: 4.4e-16; bound 1e-14.
        @test maximum(abs, sum(w; dims = 1) .- 1) <= 1.0e-14
        @test all(>=(0), w)
    end
end

@testitem "becke: gradient" setup = [Fixtures, BeckeCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    for mol in (Fixtures.water(), Fixtures.o2_triplet()), (smoothing, adjust) in ((3, true), (2, false))
        N = length(mol.atoms)
        X = BeckeCheck.random_points(mol, 50, 2)
        dw = zeros(3, N, N, 50)
        @test becke_weight_gradient!(dw, mol, X, BeckeWorkspace(mol); smoothing, size_adjust = adjust) === dw
        # Central differences with h = 1e-5; the truncation error is O(h²) and the rounding O(eps/h).
        # Measured largest difference over both molecules and options: 2.5e-10; bound 1e-8.
        h = 1.0e-5
        worst = 0.0
        for D in 1:N, c in 1:3
            wp = zeros(N, 50)
            wm = zeros(N, 50)
            becke_weights!(wp, BeckeCheck.moved(mol, D, c, h), X, BeckeWorkspace(mol); smoothing, size_adjust = adjust)
            becke_weights!(wm, BeckeCheck.moved(mol, D, c, -h), X, BeckeWorkspace(mol); smoothing, size_adjust = adjust)
            worst = max(worst, maximum(abs, (wp .- wm) ./ 2h .- dw[c, D, :, :]))
        end
        @test worst <= 1.0e-8
        # The weights sum to 1, so their derivatives sum to 0.
        @test maximum(abs, sum(dw; dims = 3)) <= 1.0e-12
    end
end

@testitem "becke: on a nucleus" setup = [Fixtures, BeckeCheck] begin
    using LinearAlgebra: I
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    mol = Fixtures.water()
    N = 3
    X = reduce(hcat, a.position for a in mol.atoms)
    w = zeros(N, N)
    becke_weights!(w, mol, X, BeckeWorkspace(mol))
    @test w == Matrix(1.0 * I(N))
    dw = zeros(3, N, N, N)
    becke_weight_gradient!(dw, mol, X, BeckeWorkspace(mol))
    # A weight is flat at its nucleus (s'(±1) = 0), so no nuclear derivative is left there.
    @test all(iszero, dw)
end

@testitem "becke: close atoms" setup = [BeckeCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    X = [0.1 0.25 0.3 -1.0 2.0; -0.2 0.0 0.1 0.4 0.5; 0.15 0.25 0.3 0.7 -0.2]
    # Two hydrogens 0.5 bohr apart: a partition of unity, and the mirror point has swapped weights.
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.5])])
    w = zeros(2, 5)
    becke_weights!(w, mol, X, BeckeWorkspace(mol))
    @test maximum(abs, sum(w; dims = 1) .- 1) <= 1.0e-14
    Xm = copy(X)
    Xm[3, :] .= 0.5 .- X[3, :]
    wm = zeros(2, 5)
    becke_weights!(wm, mol, Xm, BeckeWorkspace(mol))
    @test wm ≈ w[[2, 1], :] atol = 1.0e-15
    dw = zeros(3, 2, 2, 5)
    becke_weight_gradient!(dw, mol, X, BeckeWorkspace(mol))
    @test all(isfinite, dw)
    # The derivative against central differences (h = 1e-5, error O(h²)). Measured largest difference:
    # 2.3e-9; bound 1e-8.
    h = 1.0e-5
    function moved_weights(D, c, s)
        wm = zeros(2, 5)
        becke_weights!(wm, BeckeCheck.moved(mol, D, c, s), X, BeckeWorkspace(mol))
        return wm
    end
    worst = maximum(maximum(abs, (moved_weights(D, c, h) .- moved_weights(D, c, -h)) ./ 2h .- dw[c, D, :, :]) for D in 1:2, c in 1:3)
    @test worst <= 1.0e-8
    # Atoms on one site share the point equally; their pair is skipped.
    same = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])])
    ws2 = zeros(2, 5)
    becke_weights!(ws2, same, X, BeckeWorkspace(same))
    @test ws2 == fill(0.5, 2, 5)
    dws = zeros(3, 2, 2, 5)
    becke_weight_gradient!(dws, same, X, BeckeWorkspace(same))
    @test all(iszero, dws)
    # A single atom owns every point.
    one_atom = Molecule([Atom("O", [0.0, 0.0, 0.0])])
    w1 = zeros(1, 5)
    becke_weights!(w1, one_atom, X, BeckeWorkspace(one_atom))
    @test w1 == ones(1, 5)
end

@testitem "becke: a point the normalization floor zeroes" begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    # At the center of a ring of 60 equal atoms every cell product is 2^-59, so the normalization sum
    # (6e-17) is below the 1e-14 floor and the point has no weight; a point off the center has.
    ring = Molecule([Atom("H", [5cos(2pi * k / 60), 5sin(2pi * k / 60), 0.0]) for k in 0:59])
    X = [0.0 4.0; 0.0 0.0; 0.0 0.0]
    w = fill(7.0, 60, 2)
    becke_weights!(w, ring, X, BeckeWorkspace(ring))
    @test all(iszero, w[:, 1])
    @test sum(w[:, 2]) ≈ 1 atol = 1.0e-14
    dw = fill(7.0, 3, 60, 60, 2)
    becke_weight_gradient!(dw, ring, X, BeckeWorkspace(ring))
    @test all(iszero, dw[:, :, :, 1])
    @test all(isfinite, dw)
end

@testitem "becke: generic arrays and Float32" setup = [Fixtures, BeckeCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    X = BeckeCheck.random_points(mol, 20, 3)
    w0 = zeros(3, 20)
    becke_weights!(w0, mol, X, BeckeWorkspace(mol))
    dw0 = zeros(3, 3, 3, 20)
    becke_weight_gradient!(dw0, mol, X, BeckeWorkspace(mol))
    # A view of a larger matrix, and offset columns.
    big = zeros(3, 25)
    big[:, 4:23] = X
    wv = zeros(3, 20)
    becke_weights!(wv, mol, view(big, :, 4:23), BeckeWorkspace(mol))
    @test wv == w0
    XO = OffsetArray(X, 1:3, 0:19)
    wO = OffsetArray(zeros(3, 20), 1:3, 0:19)
    becke_weights!(wO, mol, XO, BeckeWorkspace(mol))
    @test collect(wO) == w0
    @test axes(wO) == axes(XO)
    dwO = OffsetArray(zeros(3, 3, 3, 20), 1:3, 1:3, 1:3, 0:19)
    becke_weight_gradient!(dwO, mol, XO, BeckeWorkspace(mol))
    @test collect(dwO) == dw0
    # Float32 points and workspace: the weights stay a partition of unity within a few eps.
    X32 = Float32.(X)
    ws32 = BeckeWorkspace{Float32}(3)
    w32 = zeros(Float32, 3, 20)
    becke_weights!(w32, mol, X32, ws32)
    @test eltype(w32) == Float32
    # Measured largest |Σ_A w_A − 1|: 1.2e-7 (1 eps = 1.19e-7); bound 2 eps.
    @test maximum(abs, sum(w32; dims = 1) .- 1) <= 2 * eps(Float32)
end

@testitem "becke: errors" setup = [Fixtures] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!
    mol = Fixtures.water()
    ws = BeckeWorkspace(mol)
    X = zeros(3, 4)
    @test_throws "dft: a Becke workspace needs at least 1 atom, got 0" BeckeWorkspace{Float64}(0)
    @test_throws "dft: the number of smoothing iterations must be ≥ 0, got -1" becke_weights!(zeros(3, 4), mol, X, ws; smoothing = -1)
    @test_throws "dft: points must have 3 rows indexed from 1" becke_weights!(zeros(3, 4), mol, zeros(2, 4), ws)
    @test_throws "dft: w must be 3 × npoints with the axes of the points" becke_weights!(zeros(2, 4), mol, X, ws)
    @test_throws "dft: w must be 3 × npoints with the axes of the points" becke_weights!(zeros(3, 5), mol, X, ws)
    @test_throws "dft: dw must be 3 × 3 × 3 × npoints with the axes of the points" becke_weight_gradient!(zeros(3, 3, 3, 5), mol, X, ws)
    @test_throws "dft: the Becke workspace is for 3 atoms but the molecule has 1" becke_weights!(zeros(3, 4), Molecule([Atom("H", [0.0, 0.0, 0.0])]), X, ws)
    heavy = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("Xe", [0.0, 0.0, 3.0])])
    @test_throws "dft: atom 2 has Z = 54; the Becke partition has radii for Z = 1 to 36" becke_weights!(zeros(2, 4), heavy, X, BeckeWorkspace(heavy))
end

@testitem "becke: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, BeckeCheck] begin
    using QuantumEngine: Molecule
    using QuantumEngine.DFT: DFT, BeckeWorkspace, becke_weights!, becke_weight_gradient!
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for T in (Float64, Float32)
        ws = BeckeWorkspace{T}(3)
        X = T.(BeckeCheck.random_points(mol, 8, 4))
        w = zeros(T, 3, 8)
        dw = zeros(T, 3, 3, 3, 8)
        @test (@test_noalloc becke_weights!(w, mol, X, ws)) === w
        @test (@test_noalloc becke_weight_gradient!(dw, mol, X, ws)) === dw
        M = Molecule{Float64, Vector{eltype(mol.atoms)}}
        sigs = Any[
            (becke_weights!, (Matrix{T}, M, Matrix{T}, BeckeWorkspace{T})),
            (becke_weight_gradient!, (Array{T, 4}, M, Matrix{T}, BeckeWorkspace{T})),
            (DFT._becke_cell, (T, Int)),
            (DFT._becke_check, (Matrix{T}, Int)),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
        # The helpers whose names end in ! allocate nothing.
        bang = Any[
            (DFT._becke_refresh!, (BeckeWorkspace{T}, M)),
            (DFT._becke_point!, (BeckeWorkspace{T}, Int, Bool)),
            (DFT._becke_load_point!, (BeckeWorkspace{T}, Matrix{T}, Int)),
            (DFT._becke_pair_derivatives!, (BeckeWorkspace{T}, Bool)),
        ]
        @test all(f -> f.status === :pass, test_signatures(bang; guarantees = (:typestable, :noboxing, :noalloc)))
    end
end

# The partition of Becke, J. Chem. Phys. 88, 2547 (1988), evaluated from its equations in BigFloat,
# apart from `src`: Bragg–Slater radii of H, O and Cl in bohr (the values of `BRAGG_SLATER`), `μ_ij = (r_i − r_j)/R_ij`,
# `a_ij = u/(u² − 1)` with `u = (χ − 1)/(χ + 1)`, `χ = R_i/R_j`, clamped to ±½, `ν = μ + a(1 − μ²)`,
# three iterations of `f(x) = (3x − x³)/2`, `s = (1 − f³(ν))/2`, `P_i = Π_{j≠i} s(ν_ij)`, `w = P/ΣP`.
@testitem "becke: weights against the equations of the paper" begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!
    radius = Dict("H" => big"0.661", "O" => big"1.228", "Cl" => big"1.795")
    function paper(mol, r; sign = 1, clamped = true)
        pos = [BigFloat.(a.position) for a in mol.atoms]
        R = [radius[a.symbol] for a in mol.atoms]
        rr = BigFloat.(r)
        d = [sqrt(sum(abs2, rr .- p)) for p in pos]
        f(x) = (3x - x^3) / 2
        P = ones(BigFloat, length(pos))
        for i in eachindex(pos), j in eachindex(pos)
            i == j && continue
            μ = (d[i] - d[j]) / sqrt(sum(abs2, pos[i] .- pos[j]))
            u = (R[i] / R[j] - 1) / (R[i] / R[j] + 1)
            a = sign * u / (u^2 - 1)
            clamped && (a = clamp(a, -big"0.5", big"0.5"))
            P[i] *= (1 - f(f(f(μ + a * (1 - μ^2))))) / 2
        end
        return P ./ sum(P)
    end
    # H–O: a = 0.331; H–Cl: χ = 0.368 and a = 0.587, clamped to 0.5; O–Cl: a = 0.195.
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 1.8]), Atom("Cl", [1.5, 0.0, 3.0])])
    X = [0.3 -0.4 1.0 0.9; 0.1 0.5 -0.2 0.0; 0.7 1.2 2.4 1.4]
    w = zeros(3, 4)
    becke_weights!(w, mol, X, BeckeWorkspace(mol))
    # Measured largest difference to the BigFloat value: 1.1e-16; bound 2e-15.
    worst = maximum(abs(w[A, p] - Float64(paper(mol, X[:, p])[A])) for A in 1:3, p in 1:4)
    @test worst <= 2.0e-15
    # The points tell the variants apart: a flipped sign of a, and no clamp, move a weight by more than
    # 1e-3 (measured largest: 0.71 and 0.021, so a sign flip fails the first check and a missing clamp fails the second).
    @test maximum(abs(w[A, p] - Float64(paper(mol, X[:, p]; sign = -1)[A])) for A in 1:3, p in 1:4) > 1.0e-3
    @test maximum(abs(w[A, p] - Float64(paper(mol, X[:, p]; clamped = false)[A])) for A in 1:3, p in 1:4) > 1.0e-3
end
