# The Becke weight-derivative contraction of `DFT`: against the full derivative array, against
# central differences of the energy it differentiates and against PureTaylor differentiation of the
# weights; small and zero host weights, invariance, Float32, generic arrays and the StrictMode policy.

@testmodule BeckeContractCheck begin
    using Random: Xoshiro
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient!

    # `npts` points from `random_points(mol, npts, seed)`, each with a random host among the atoms
    # whose weight there is at least `floor`, random `q` in [-½, ½) and `c = q w_host`.
    function setup(random_points, mol, npts, seed; floor = 1.0e-14, smoothing = 3, size_adjust = true)
        N = length(mol.atoms)
        X = random_points(mol, npts, seed)
        w = zeros(N, npts)
        becke_weights!(w, mol, X, BeckeWorkspace(mol); smoothing, size_adjust)
        rng = Xoshiro(seed + 100)
        hosts = [rand(rng, findall(>=(floor), w[:, p])) for p in 1:npts]
        q = rand(rng, npts) .- 0.5
        c = [q[p] * w[hosts[p], p] for p in 1:npts]
        return X, hosts, q, c
    end

    # The contraction by hand from `becke_weight_gradient!`, and per entry the sum of the absolute
    # values of the terms it adds.
    function by_hand(mol, X, hosts, c)
        N = length(mol.atoms)
        npts = size(X, 2)
        dw = zeros(3, N, N, npts)
        becke_weight_gradient!(dw, mol, X, BeckeWorkspace(mol))
        w = zeros(N, npts)
        becke_weights!(w, mol, X, BeckeWorkspace(mol))
        G = zeros(N, 3)
        A = zeros(N, 3)
        for p in 1:npts, D in 1:N, k in 1:3
            H = hosts[p]
            D == H && continue
            t = c[p] / w[H, p] * dw[k, D, H, p]
            G[D, k] += t
            G[H, k] -= t
            A[D, k] += abs(t)
            A[H, k] += abs(t)
        end
        return G, A
    end

    # `Σ_p q_p w_{hosts[p]}(r_p)` with coordinate `k` of atom `D` and the points it hosts moved by `s`.
    function hosted_sum(moved, mol, X, hosts, q, D, k, s; smoothing = 3, size_adjust = true)
        Xs = copy(X)
        for p in axes(X, 2)
            hosts[p] == D && (Xs[k, p] += s)
        end
        w = zeros(length(mol.atoms), size(X, 2))
        becke_weights!(w, moved(mol, D, k, s), Xs, BeckeWorkspace(mol); smoothing, size_adjust)
        return sum(q[p] * w[hosts[p], p] for p in axes(X, 2))
    end
end

@testitem "becke contract: equals full array" setup = [Fixtures, BeckeCheck, BeckeContractCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weight_gradient_contract!
    for mol in (Fixtures.water(), Fixtures.benzene())
        N = length(mol.atoms)
        X, hosts, q, c = BeckeContractCheck.setup(BeckeCheck.random_points, mol, 200, 1)
        G = zeros(N, 3)
        @test becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol)) === G
        Gr, A = BeckeContractCheck.by_hand(mol, X, hosts, c)
        # Rounding bound c · eps · N · Σ|terms| with c = 4 and N = natoms, the terms of the derivative
        # of the normalization sum, which the two forms add in another order. Measured largest
        # |G − Gr| / (eps · Σ|terms|): 0.50 on water, 1.09 on benzene.
        @test all(abs.(G .- Gr) .<= 4 * eps() * N .* A)
        # Each term is added to one atom and subtracted from the host, so the column sums are
        # rounding: c · eps · N · Σ|terms| with c = 2 and N = 200 points accumulated. Measured
        # largest |Σ_D G[D, k]|: 2.3e-16 on water, 1.2e-15 on benzene.
        @test all(abs.(sum(G; dims = 1)) .<= 2 * eps() * 200 .* sum(A; dims = 1))
        # The call adds to G: a second call doubles it.
        becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol))
        @test all(abs.(G .- 2 .* Gr) .<= 8 * eps() * N .* A)
    end
end

@testitem "becke contract: fd" setup = [Fixtures, BeckeCheck, BeckeContractCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weight_gradient_contract!
    # The derivative of `F = Σ_p q_p w_host(r_p)`, every point moving with its host, against central
    # differences at 50 points over every coordinate: h = 1e-5, truncation O(h²), rounding O(eps/h).
    # Measured-margin class: the truncation h² F'''/6 of the Becke cell function has no closed
    # bound. Measured largest difference over both molecules and options: 6.1e-11; bound 6e-10 (10×).
    for mol in (Fixtures.water(), Fixtures.o2_triplet()), (smoothing, size_adjust) in ((3, true), (2, false))
        N = length(mol.atoms)
        X, hosts, q, c = BeckeContractCheck.setup(BeckeCheck.random_points, mol, 50, 2; smoothing, size_adjust)
        G = zeros(N, 3)
        becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol); smoothing, size_adjust)
        h = 1.0e-5
        F(D, k, s) = BeckeContractCheck.hosted_sum(BeckeCheck.moved, mol, X, hosts, q, D, k, s; smoothing, size_adjust)
        worst = maximum(abs((F(D, k, h) - F(D, k, -h)) / 2h - G[D, k]) for D in 1:N, k in 1:3)
        @test worst <= 6.0e-10
    end
end

@testitem "becke contract: PureTaylor" setup = [Fixtures, BeckeCheck, BeckeContractCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient_contract!
    using PureTaylor: Taylor, variable
    # The derivative of `F = Σ_p q_p w_host(r_p)` by forward differentiation of `becke_weights!`: every
    # nuclear coordinate is a first-order PureTaylor variable, and each point moves with its host.
    for mol in (Fixtures.water(), Fixtures.o2_triplet()), (smoothing, size_adjust) in ((3, true), (2, false))
        N = length(mol.atoms)
        NV = 3N
        S = Taylor{NV, 1, (1 << NV) - 1, Float64, NV + 1}
        atoms = [
            Atom(a.symbol, [convert(S, variable(Val(NV), Val(1), Val(3(A - 1) + k), a.position[k])) for k in 1:3])
                for (A, a) in enumerate(mol.atoms)
        ]
        X, hosts, q, c = BeckeContractCheck.setup(BeckeCheck.random_points, mol, 50, 2; smoothing, size_adjust)
        XS = [convert(S, X[k, p]) + (atoms[hosts[p]].position[k] - mol.atoms[hosts[p]].position[k]) for k in 1:3, p in axes(X, 2)]
        wS = Matrix{S}(undef, N, size(X, 2))
        becke_weights!(wS, Molecule(atoms), XS, BeckeWorkspace{S}(N); smoothing, size_adjust)
        F = sum(q[p] * wS[hosts[p], p] for p in axes(X, 2))
        Gad = [F.c[1 + 3(D - 1) + k] for D in 1:N, k in 1:3]
        G = zeros(N, 3)
        becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol); smoothing, size_adjust)
        _, A = BeckeContractCheck.by_hand(mol, X, hosts, c)
        # Rounding bound c · eps · N · Σ|terms| with c = 4 and N = natoms, as in "equals full array".
        # Measured largest |G − Gad| / (eps · Σ|terms|): 2.04 on water, 1.33 on O₂.
        @test all(abs.(G .- Gad) .<= 4 * eps() * N .* A)
    end
end

@testitem "becke contract: small weights, nuclei and close atoms" setup = [Fixtures, BeckeCheck, BeckeContractCheck] begin
    using QuantumEngine: Atom, Molecule
    using QuantumEngine.DFT: BeckeWorkspace, becke_weights!, becke_weight_gradient_contract!
    mol = Fixtures.water()
    # Host weights between the grid's 1e-14 floor and 1e-8: `c / w_host` stays finite and the result
    # matches the full array within the bound of "equals full array" (measured largest ratio 3.3).
    Xr = BeckeCheck.random_points(mol, 5000, 7)
    w = zeros(3, 5000)
    becke_weights!(w, mol, Xr, BeckeWorkspace(mol))
    sel = [(p, A) for p in 1:5000 for A in 1:3 if 1.0e-14 <= w[A, p] <= 1.0e-8][1:40]
    X = Xr[:, first.(sel)]
    hosts = last.(sel)
    c = [range(-1, 1; length = 40)[i] * w[hosts[i], first(sel[i])] for i in 1:40]
    G = zeros(3, 3)
    becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol))
    Gr, A = BeckeContractCheck.by_hand(mol, X, hosts, c)
    @test all(isfinite, G)
    @test any(!iszero, G)
    @test all(abs.(G .- Gr) .<= 4 * eps() * 3 .* A)
    # A point on its host's nucleus: the weight is flat there (s'(±1) = 0), so nothing is added.
    nuclei = reduce(hcat, a.position for a in mol.atoms)
    G0 = zeros(3, 3)
    becke_weight_gradient_contract!(G0, mol, nuclei, [1, 2, 3], [0.7, -0.3, 1.1], BeckeWorkspace(mol))
    @test all(iszero, G0)
    # A point on another nucleus has host weight 0: skipped with c = 0, an error otherwise.
    becke_weight_gradient_contract!(G0, mol, nuclei, [2, 1, 1], [0.0, 0.0, 0.0], BeckeWorkspace(mol))
    @test all(iszero, G0)
    @test_throws "dft: point 1 has a nonzero c but the Becke weight of its host 2 is 0" becke_weight_gradient_contract!(
        G0, mol, nuclei, [2, 1, 1], [1.0, 0.0, 0.0], BeckeWorkspace(mol)
    )
    # At the center of a ring of 60 equal atoms the normalization sum is below its floor, so every
    # weight there is 0.
    ring = Molecule([Atom("H", [5cos(2pi * k / 60), 5sin(2pi * k / 60), 0.0]) for k in 0:59])
    @test_throws "dft: point 1 has a nonzero c but the Becke weight of its host 1 is 0" becke_weight_gradient_contract!(
        zeros(60, 3), ring, zeros(3, 1), [1], [1.0], BeckeWorkspace(ring)
    )
    # Two hydrogens 0.5 bohr apart, against central differences (h = 1e-5). Measured largest
    # difference: 1.8e-9; bound 2e-8.
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.5])])
    Xc = [0.1 0.25 0.3 -1.0 2.0; -0.2 0.0 0.1 0.4 0.5; 0.15 0.25 0.3 0.7 -0.2]
    hc = [1, 2, 1, 2, 1]
    qc = [0.3, -0.2, 0.5, 0.1, 0.7]
    wc = zeros(2, 5)
    becke_weights!(wc, h2, Xc, BeckeWorkspace(h2))
    Gc = zeros(2, 3)
    becke_weight_gradient_contract!(Gc, h2, Xc, hc, [qc[p] * wc[hc[p], p] for p in 1:5], BeckeWorkspace(h2))
    F(D, k, s) = BeckeContractCheck.hosted_sum(BeckeCheck.moved, h2, Xc, hc, qc, D, k, s)
    @test maximum(abs((F(D, k, 1.0e-5) - F(D, k, -1.0e-5)) / 2.0e-5 - Gc[D, k]) for D in 1:2, k in 1:3) <= 2.0e-8
    # Atoms on one site share every point equally and their pair is skipped: no derivative.
    same = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 0.0])])
    Gs = zeros(2, 3)
    becke_weight_gradient_contract!(Gs, same, Xc, hc, fill(0.5, 5), BeckeWorkspace(same))
    @test all(iszero, Gs)
end

@testitem "becke contract: generic arrays and Float32" setup = [Fixtures, BeckeCheck, BeckeContractCheck] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weight_gradient_contract!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    X, hosts, q, c = BeckeContractCheck.setup(BeckeCheck.random_points, mol, 50, 3; floor = 1.0e-6)
    G = zeros(3, 3)
    becke_weight_gradient_contract!(G, mol, X, hosts, c, BeckeWorkspace(mol))
    # A view of a larger matrix, and offset points, hosts, coefficients and G.
    big = zeros(3, 55)
    big[:, 4:53] = X
    Gv = zeros(3, 3)
    becke_weight_gradient_contract!(Gv, mol, view(big, :, 4:53), view([0; hosts; 0], 2:51), view([0.0; c; 0.0], 2:51), BeckeWorkspace(mol))
    @test Gv == G
    GO = OffsetArray(zeros(3, 3), 0:2, -1:1)
    becke_weight_gradient_contract!(GO, mol, OffsetArray(X, 1:3, 0:49), OffsetArray(hosts, 0:49), OffsetArray(c, 0:49), BeckeWorkspace(mol))
    @test collect(GO) == G
    # Float32 against Float64, at host weights of at least 1e-6 (a smaller Float64 weight can round to
    # 0 in Float32). Measured-margin class: the Float32 result also carries the rounding of the points
    # and of c to Float32, scaled by the slope of the cell function, which has no closed bound.
    # Measured largest difference relative to max|G|: 1.6e-6 (13 eps(Float32)); bound 1.6e-5 (10×).
    G32 = zeros(Float32, 3, 3)
    becke_weight_gradient_contract!(G32, mol, Float32.(X), hosts, Float32.(c), BeckeWorkspace{Float32}(3))
    @test eltype(G32) == Float32
    @test maximum(abs, G32 .- G) <= 1.6e-5 * maximum(abs, G)
end

@testitem "becke contract: errors" setup = [Fixtures] begin
    using QuantumEngine.DFT: BeckeWorkspace, becke_weight_gradient_contract!
    mol = Fixtures.water()
    ws = BeckeWorkspace(mol)
    X = [0.1 0.5 -1.0; 0.2 0.0 0.3; 0.3 -0.4 1.5]
    c = [1.0, 1.0, 1.0]
    @test_throws "dft: G must be 3 × 3, but its size is (2, 3)" becke_weight_gradient_contract!(zeros(2, 3), mol, X, [1, 2, 3], c, ws)
    @test_throws "dft: G must be 3 × 3, but its size is (3, 2)" becke_weight_gradient_contract!(zeros(3, 2), mol, X, [1, 2, 3], c, ws)
    @test_throws "dft: hosts and c must have the axes of the points' columns" becke_weight_gradient_contract!(zeros(3, 3), mol, X, [1, 2], c, ws)
    @test_throws "dft: hosts and c must have the axes of the points' columns" becke_weight_gradient_contract!(zeros(3, 3), mol, X, [1, 2, 3], [1.0], ws)
    @test_throws "dft: point 3 has host 4; hosts must be in 1:3" becke_weight_gradient_contract!(zeros(3, 3), mol, X, [1, 2, 4], c, ws)
    @test_throws "dft: point 1 has host 0; hosts must be in 1:3" becke_weight_gradient_contract!(zeros(3, 3), mol, X, [0, 2, 3], c, ws)
    @test_throws "dft: points must have 3 rows indexed from 1" becke_weight_gradient_contract!(zeros(3, 3), mol, zeros(2, 3), [1, 2, 3], c, ws)
    @test_throws "dft: the number of smoothing iterations must be ≥ 0, got -1" becke_weight_gradient_contract!(
        zeros(3, 3), mol, X, [1, 2, 3], c, ws; smoothing = -1
    )
end

@testitem "becke_weight_gradient_contract!: allocation-free" tags = [:checks] setup = [Fixtures, BeckeCheck] begin
    using QuantumEngine: Molecule
    using QuantumEngine.DFT: DFT, BeckeWorkspace, becke_weight_gradient_contract!
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for T in (Float64, Float32)
        ws = BeckeWorkspace{T}(3)
        X = T.(BeckeCheck.random_points(mol, 8, 4))
        wt = DFT.becke_weights!(zeros(T, 3, 8), mol, X, ws)
        hosts = [argmax(wt[:, p]) for p in 1:8]
        G = zeros(T, 3, 3)
        c = fill(T(1.0e-3), 8)
        @test (@test_noalloc becke_weight_gradient_contract!(G, mol, X, hosts, c, ws)) === G
        @test (@test_noalloc becke_weight_gradient_contract!(G, mol, X, hosts, c, ws; smoothing = 2, size_adjust = false)) === G
        M = Molecule{Float64, Vector{eltype(mol.atoms)}}
        sigs = Any[(becke_weight_gradient_contract!, (Matrix{T}, M, Matrix{T}, Vector{Int}, Vector{T}, BeckeWorkspace{T}))]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
        bang = Any[
            (DFT._becke_directions!, (BeckeWorkspace{T},)),
            (DFT._becke_inverse_distances!, (BeckeWorkspace{T},)),
            (DFT._becke_pair_coefficients!, (BeckeWorkspace{T}, Bool)),
            (DFT._becke_exclusive_products!, (BeckeWorkspace{T}, Int)),
            (DFT._becke_contract_point!, (BeckeWorkspace{T}, Int, Bool)),
            (DFT._becke_others, (BeckeWorkspace{T}, Int, Int)),
            (DFT._becke_pair_derivatives!, (BeckeWorkspace{T}, Bool)),
        ]
        @test all(f -> f.status === :pass, test_signatures(bang; guarantees = (:typestable, :noboxing, :noalloc)))
    end
end
