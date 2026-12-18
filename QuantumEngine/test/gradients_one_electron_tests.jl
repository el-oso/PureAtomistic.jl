# The one-electron and Pulay gradients of `Gradients`: against PureTaylor derivatives of the
# fixed-density energies `tr(P (T + V))` and `tr(W S)` (basis centers and nuclei as Taylor numbers),
# point charges, translational invariance, Float32, generic arrays, allocation and errors.

@testmodule OneGrad begin
    using QuantumEngine
    using PureTaylor: Taylor
    using StaticArrays: SVector
    using QuantumEngine.Basis: Shell
    using QuantumEngine.System: Atom, Molecule, PointCharge
    using QuantumEngine.SCF: run_scf, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.Gradients: energy_weighted_density!
    using QuantumEngine.Integrals: OneElectronWorkspace, kinetic_gradient!, nuclear_attraction_gradient!, overlap_gradient!
    using QuantumEngine: Integrals

    export converged, with_charges, taylor_system, taylor_matrices, abs_sums, slot

    # Converged restricted Hartree–Fock of `mol` in `basis`: the basis set, the total density P and
    # the energy-weighted density W.
    function converged(mol, basis = "6-31g*")
        bs = build_basis(mol, basis)
        r = run_scf(RestrictedReference(), mol, bs, HartreeFock(DirectJK()); options = SCFOptions(energy_tol = 1.0e-10))
        n = bs.nao
        W = zeros(n, n)
        energy_weighted_density!(W, zeros(n, 2n), r.mo_coefficients[1], r.mo_energies[1], r.occupations[1], r.n_alpha + r.n_beta)
        return bs, r.density[1], W
    end

    # `mol` with two point charges, one on each side of the molecular plane.
    with_charges(mol) = Molecule(
        mol.atoms; point_charges = [PointCharge(-0.8, SVector(3.0, 0.4, 0.2)), PointCharge(0.4, SVector(-0.5, 2.5, 1.5))]
    )

    # The multi-index of the first derivative in variable `i` of `N`.
    slot(N, i) = ntuple(j -> Int(j == i), N)

    # `bs` and `mol` with the centers and the nuclei as first-order Taylor numbers in the `3 natom`
    # coordinates, coordinate `k` of atom `a` the variable `3(a − 1) + k`; point charges are constants.
    function taylor_system(bs, mol)
        na = length(mol.atoms)
        N, K = 3na, 1
        L = binomial(N + K, K)
        S = Taylor{N, K, (1 << N) - 1, Float64, L}
        var(a, k, x) = S(ntuple(j -> j == 1 ? x : (j == 1 + 3(a - 1) + k ? 1.0 : 0.0), L))
        shells = map(bs.shells) do s
            Shell{S}(SVector{3, S}(ntuple(k -> var(s.atom, k, s.center[k]), 3)), s.atom, s.l, S.(s.exponents), S.(s.coefficients), s.ao_offset)
        end
        atoms = [Atom{S}(a.Z, a.symbol, SVector{3, S}(ntuple(k -> var(i, k, a.position[k]), 3)), a.ghost, S(a.mass)) for (i, a) in enumerate(mol.atoms)]
        q = [PointCharge(S(c.charge), SVector{3, S}(ntuple(k -> S(c.position[k]), 3))) for c in mol.point_charges]
        return BasisSet(shells, bs.nao, bs.name), Molecule(atoms; point_charges = q), N
    end

    # The Taylor-number matrices of the kinetic, nuclear-attraction and overlap integrals.
    function taylor_matrices(tb, tmol)
        S = typeof(tb.shells[1].exponents[1])
        WS = Integrals.OneElectronWorkspace{S, typeof(Integrals.boys!)}
        ws = Integrals._one_scratch(WS, Integrals._check_lmax(tb), Integrals.boys!, 1, 0, WS[], Matrix{S}[], nothing)
        n = tb.nao
        Tm, V, Sm = zeros(S, n, n), zeros(S, n, n), zeros(S, n, n)
        Integrals._one_electron!(Integrals._kinetic_kernel!, Tm, tb, ws, 1, 1)
        Integrals._one_electron!(Integrals._nuclear_kernel!, V, tb, ws, 1, 1, tmol)
        Integrals._one_electron!(Integrals._overlap_kernel!, Sm, tb, ws, 1, 1)
        return Tm, V, Sm
    end

    # `Σ_μν |D_μν| |X_μν|`, the absolute sum that bounds the rounding of `Σ D X`.
    abs_sum(D, X) = sum(abs.(D) .* abs.(X))

    # The absolute sums of the contractions that `one_electron_gradient!` (`kind = :one`) and
    # `pulay_gradient!` (`:pulay`) form for every atom and axis, as `natom × 3`.
    function abs_sums(kind, bs, mol, D)
        ws = OneElectronWorkspace(bs)
        n = bs.nao
        d1, d2 = ntuple(_ -> zeros(n, n), 3), ntuple(_ -> zeros(n, n), 3)
        A = zeros(length(mol.atoms), 3)
        for a in eachindex(mol.atoms)
            if kind === :one
                kinetic_gradient!(d1, bs, a, ws)
                nuclear_attraction_gradient!(d2, bs, mol, a, ws)
            else
                overlap_gradient!(d1, bs, a, ws)
            end
            for k in 1:3
                A[a, k] = abs_sum(D, d1[k]) + (kind === :one ? abs_sum(D, d2[k]) : 0.0)
            end
        end
        return A
    end
end

# Against the first-order part of `Σ_μν P_μν (T_μν + V_μν)` on Taylor numbers whose variables are the
# coordinates of the atoms: class (b). The analytic and the Taylor integrals are different arithmetic
# for the same value, each entry a sum of Hermite terms, and the contraction adds the rounding of its
# sum of `nao²` products: `|G − g| ≤ c eps N Σ|P||∂X|` with c = 8 and N = nao² + 8. Each of the two
# evaluations rounds an entry of `∂X` and each product and partial sum of the contraction at most
# once (at most nao² + 2 roundings of relative size eps in the contraction), so the sum of the two
# error bounds is below this with room for the kernels' own few roundings per entry. The measured
# largest ratio of the error to the bound is 1.0e-3 (water) and 6.4e-4 (with point charges).

@testitem "one-electron gradient: taylor" setup = [Fixtures, OneGrad] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!
    using PureTaylor: coefficient
    bs, P, _ = OneGrad.converged(Fixtures.water())
    for mol in (Fixtures.water(), OneGrad.with_charges(Fixtures.water()))
        n = bs.nao
        tb, tmol, N = OneGrad.taylor_system(bs, mol)
        Tm, V, _ = OneGrad.taylor_matrices(tb, tmol)
        E = sum(P[μ, ν] * (Tm[μ, ν] + V[μ, ν]) for μ in 1:n, ν in 1:n)
        G = zeros(length(mol.atoms), 3)
        gw = OneElectronGradientWorkspace(bs)
        @test one_electron_gradient!(G, gw, P, mol) === G
        A = OneGrad.abs_sums(:one, bs, mol, P)
        ratio = 0.0
        for a in eachindex(mol.atoms), k in 1:3
            g = coefficient(E, OneGrad.slot(N, 3(a - 1) + k))
            bound = 8 * eps(Float64) * (n^2 + 8) * A[a, k]
            ratio = max(ratio, abs(G[a, k] - g) / bound)
            @test abs(G[a, k] - g) <= bound
        end
        println("one-electron taylor (", length(mol.point_charges), " point charges): largest |G − g| / bound = ", ratio)
        # The gradient is added into G.
        G2 = ones(length(mol.atoms), 3)
        one_electron_gradient!(G2, gw, P, mol)
        @test all(abs.(G2 .- 1 .- G) .<= 8 * eps(Float64) * (1 .+ abs.(G)))
    end
end

# `−Σ_μν W_μν S_μν` on Taylor numbers, bounded as above with the overlap derivative.
@testitem "pulay gradient: taylor" setup = [Fixtures, OneGrad] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, pulay_gradient!
    using PureTaylor: coefficient
    mol = Fixtures.water()
    bs, _, W = OneGrad.converged(mol)
    n = bs.nao
    tb, tmol, N = OneGrad.taylor_system(bs, mol)
    _, _, Sm = OneGrad.taylor_matrices(tb, tmol)
    E = sum(W[μ, ν] * Sm[μ, ν] for μ in 1:n, ν in 1:n)
    G = zeros(3, 3)
    gw = OneElectronGradientWorkspace(bs)
    @test pulay_gradient!(G, gw, W) === G
    A = OneGrad.abs_sums(:pulay, bs, mol, W)
    ratios = zeros(3, 3)
    for a in 1:3, k in 1:3
        g = -coefficient(E, OneGrad.slot(N, 3(a - 1) + k))
        bound = 8 * eps(Float64) * (n^2 + 8) * A[a, k]
        ratios[a, k] = abs(G[a, k] - g) / bound
        @test abs(G[a, k] - g) <= bound
    end
    println("pulay taylor: largest |G − g| / bound = ", maximum(ratios))
    @test maximum(abs, G) > 1.0e-3
end

# Without point charges the nuclei carry the whole dependence, so the atoms' gradients sum to zero;
# the bound is that of the translational-invariance item of the integral derivatives (8 eps N Σ|…|, N the
# number of derivative matrices summed) plus the rounding of the contraction.
@testitem "one-electron and pulay gradients: invariance" setup = [Fixtures, OneGrad] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
    for mol in (Fixtures.water(), Fixtures.water_eri())
        bs, P, W = OneGrad.converged(mol, "6-31g")
        n = bs.nao
        na = length(mol.atoms)
        gw = OneElectronGradientWorkspace(bs)
        G1, G2 = zeros(na, 3), zeros(na, 3)
        one_electron_gradient!(G1, gw, P, mol)
        pulay_gradient!(G2, gw, W)
        A1, A2 = OneGrad.abs_sums(:one, bs, mol, P), OneGrad.abs_sums(:pulay, bs, mol, W)
        for k in 1:3
            @test abs(sum(G1[:, k])) <= 8 * eps(Float64) * (3na + n^2) * sum(A1[:, k])
            @test abs(sum(G2[:, k])) <= 8 * eps(Float64) * (na + n^2) * sum(A2[:, k])
        end
    end
end

# A Float32 workspace on the Float32 basis set against the Float64 gradient at the same (rounded)
# geometry and density: the basis rounds each exponent and coefficient once, and the K² primitive-pair
# terms of an entry take at most 8 Float32 roundings each (the bound of the one-electron Float32
# item), carried through the contraction's absolute sum: `|G32 − G64| ≤ 8 eps(Float32) K² (nao² + 8) Σ|P||∂X|`.
@testitem "one-electron and pulay gradients: Float32" setup = [Fixtures, OneGrad] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
    using QuantumEngine.System: Atom, Molecule
    mol = Fixtures.water()
    bs, P, W = OneGrad.converged(mol)
    mol32 = Molecule([Atom(a.symbol, Float32.(a.position)) for a in mol.atoms])
    bs32 = build_basis(mol32, "6-31g*", Float32)
    mol_r = Molecule([Atom(a.symbol, Float64.(Float32.(a.position))) for a in mol.atoms])
    P32, W32 = Float32.(P), Float32.(W)
    n, na = bs.nao, 3
    K = maximum(length(s.exponents) for s in bs32.shells)
    g1, g2 = zeros(na, 3), zeros(na, 3)
    g132, g232 = zeros(Float32, na, 3), zeros(Float32, na, 3)
    one_electron_gradient!(g1, OneElectronGradientWorkspace(bs), Float64.(P32), mol_r)
    pulay_gradient!(g2, OneElectronGradientWorkspace(bs), Float64.(W32))
    @test one_electron_gradient!(g132, OneElectronGradientWorkspace(bs32), P32, mol32) === g132
    @test pulay_gradient!(g232, OneElectronGradientWorkspace(bs32), W32) === g232
    A1, A2 = OneGrad.abs_sums(:one, bs, mol_r, Float64.(P32)), OneGrad.abs_sums(:pulay, bs, mol_r, Float64.(W32))
    c = 8 * eps(Float32) * K^2 * (n^2 + 8)
    @test all(abs.(Float64.(g132) .- g1) .<= c .* A1)
    @test all(abs.(Float64.(g232) .- g2) .<= c .* A2)
end

# `view` and `OffsetArray` density matrices give the results of an `Array`, `==`.
@testitem "one-electron and pulay gradients: generic arrays" setup = [Fixtures, OneGrad] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs, P, W = OneGrad.converged(mol)
    n = bs.nao
    gw = OneElectronGradientWorkspace(bs)
    G1, G2 = zeros(3, 3), zeros(3, 3)
    one_electron_gradient!(G1, gw, P, mol)
    pulay_gradient!(G2, gw, W)
    off(M) = OffsetArray(M, 0:(n - 1), 5:(n + 4))
    function in_larger(M)
        B = fill(NaN, n + 2, n + 3)
        B[2:(n + 1), 3:(n + 2)] .= M
        return view(B, 2:(n + 1), 3:(n + 2))
    end
    for f in (off, in_larger)
        G = zeros(3, 3)
        one_electron_gradient!(G, gw, f(P), mol)
        @test G == G1
        G = zeros(3, 3)
        pulay_gradient!(G, gw, f(W))
        @test G == G2
    end
    # G a view of a larger matrix.
    B = zeros(5, 5)
    v = view(B, 2:4, 2:4)
    one_electron_gradient!(v, gw, P, mol)
    @test v == G1
    @test iszero(B[1, :]) && iszero(B[:, 1]) && iszero(B[5, :]) && iszero(B[:, 5])
end

@testitem "one-electron and pulay gradients: errors" setup = [Fixtures] begin
    using QuantumEngine.Gradients: OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
    using OffsetArrays: OffsetArray
    using QuantumEngine.System: Molecule
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g*")
    n = bs.nao
    gw = OneElectronGradientWorkspace(bs)
    P = zeros(n, n)
    @test_throws "gradients: G must be 3 × 3 for 3 atoms, got 2 × 3" one_electron_gradient!(zeros(2, 3), gw, P, mol)
    @test_throws "gradients: G must be 3 × 3 for 3 atoms, got 3 × 2" pulay_gradient!(zeros(3, 2), gw, P)
    @test_throws "gradients: the basis set has functions on atom 3, above the 1 atoms given" pulay_gradient!(zeros(1, 3), gw, P)
    @test_throws "gradients: the basis set has functions on atom 3, above the 2 atoms given" one_electron_gradient!(zeros(2, 3), gw, P, Molecule(mol.atoms[1:2]))
    # A row of an atom without basis functions receives zero.
    Gx = fill(7.0, 4, 3)
    pulay_gradient!(Gx, gw, P .+ 1)
    @test Gx[4, :] == fill(7.0, 3)
    @test_throws "gradients: P must be $n × $n for the workspace's basis set, got $(n - 1) × $n" one_electron_gradient!(zeros(3, 3), gw, zeros(n - 1, n), mol)
    @test_throws "gradients: W must be $n × $n for the workspace's basis set, got $n × $(n + 1)" pulay_gradient!(zeros(3, 3), gw, zeros(n, n + 1))
    @test_throws ArgumentError one_electron_gradient!(OffsetArray(zeros(3, 3), 0:2, 1:3), gw, P, mol)
    # A threaded workspace gives the serial result and closes.
    tw = OneElectronGradientWorkspace(bs; nworkers = 2)
    Pr = fill(0.01, n, n)
    Ga, Gb = zeros(3, 3), zeros(3, 3)
    one_electron_gradient!(Ga, gw, Pr, mol)
    one_electron_gradient!(Gb, tw, Pr, mol)
    @test Ga == Gb
    @test isnothing(close(tw))
end

@testitem "one-electron and pulay gradients: StrictMode policy" tags = [:checks] setup = [Fixtures] begin
    using QuantumEngine.Gradients: Gradients, OneElectronGradientWorkspace, one_electron_gradient!, pulay_gradient!
    using QuantumEngine.System: Atom, Molecule
    using OffsetArrays: OffsetArray
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for T in (Float64, Float32)
        molT = Molecule([Atom(a.symbol, T.(a.position)) for a in mol.atoms])
        bs = build_basis(molT, "6-31g*", T)
        gw = OneElectronGradientWorkspace(bs)
        P = fill(T(0.01), bs.nao, bs.nao)
        G = zeros(T, 3, 3)
        @test (@test_noalloc one_electron_gradient!(G, gw, P, molT)) === G
        @test (@test_noalloc pulay_gradient!(G, gw, P)) === G
        @test all(isfinite, G)
        M, WS = Matrix{T}, typeof(gw)
        sigs = Any[
            (one_electron_gradient!, (M, WS, M, typeof(molT))),
            (pulay_gradient!, (M, WS, M)),
            (Gradients._lower_dot, (M, M)),
            (Gradients._check_contraction, (M, Int, Bool, M, WS, String)),
            (Gradients.OneElectronGradientWorkspace, (typeof(bs),)),
            (close, (WS,)),
        ]
        V = typeof(view(P, 1:(bs.nao), 1:(bs.nao)))
        O = typeof(OffsetArray(P, 0:(bs.nao - 1), 0:(bs.nao - 1)))
        gen = Any[]
        for D in (V, O)
            push!(gen, (one_electron_gradient!, (M, WS, D, typeof(molT))), (pulay_gradient!, (M, WS, D)))
        end
        @test all(f -> f.status === :pass, test_signatures([sigs; gen]; guarantees = (:typestable, :noboxing)))
        @test all(f -> f.status === :pass, test_signatures([sigs[1:2]; gen]; guarantees = (:noalloc,)))
    end
end
