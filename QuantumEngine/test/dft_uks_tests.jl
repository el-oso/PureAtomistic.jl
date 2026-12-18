# The unrestricted exchange-correlation energy and potential on the molecular grid.

@testmodule UXCCheck begin
    using LinearAlgebra: Diagonal
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, UnrestrictedReference, RestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: XCWorkspace, resolve_functional, xc_energy_potential!

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    uhf(mol, name) = run_scf(UnrestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)
    rhf(mol, name) = run_scf(RestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)

    # E_xc, Vα and Vβ of the functional `method` for `Pα` and `Pβ` on `grid`.
    function evaluate(method, grid, bs, Pα, Pβ; nworkers = 1)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs; nworkers)
        try
            Vα = zeros(bs.nao, bs.nao)
            Vβ = zeros(bs.nao, bs.nao)
            E = xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)
            return E, Vα, Vβ
        finally
            close(ws)
        end
    end

    # A reweighting of the first `length(d)` occupied orbitals of a spin: P ± h δP stays positive
    # semi-definite for h < 1, so no density goes negative.
    perturbation(C, d) = (Ck = C[:, axes(d, 1)]; Ck * Diagonal(d) * Ck')
end

@testitem "uks: closed shell equals restricted" setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(UXCCheck.rhf(mol, "6-31g"))
    grid = build_grid(mol, bs, grid_level_spec(1))
    for method in (:lda, :pbe, :b3lyp)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        V = zeros(bs.nao, bs.nao)
        E = xc_energy_potential!(V, ws, P)
        close(ws)
        Eu, Vα, Vβ = UXCCheck.evaluate(method, grid, bs, P ./ 2, P ./ 2)
        # PureXC's polarized LYP returns vρα and vρβ that differ by up to 3.1 eps relative, at 3% of 20000
        # random points with ρα = ρβ, so BLYP and B3LYP give Vα and Vβ that differ in the last bit of a few
        # entries. Measured on arm64 and x86_64 (water, 6-31G, level 1): |Vα - Vβ| at most 0.05 eps max|V|
        # in 2 to 6 entries; |E - Eu| at most 0.9 eps|E|; |Vα - V| and |Vβ - V| at most 1.4 eps max|V|.
        # Each potential is held to 4 eps max|V| of V, so Vα and Vβ agree to twice that.
        @test abs(E - Eu) <= 4 * eps() * abs(E)
        @test maximum(abs.(Vα .- V)) <= 4 * eps() * maximum(abs.(V))
        @test maximum(abs.(Vβ .- V)) <= 4 * eps() * maximum(abs.(V))
        @test maximum(abs.(Vα .- Vβ)) <= 8 * eps() * maximum(abs.(V))
    end
end

@testitem "uks: potential is the derivative" setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: alpha_density, beta_density
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = UXCCheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    δα = UXCCheck.perturbation(r.mo_coefficients[1], [1.0, -0.7, 0.4, 0.9, -0.3, 0.5, -0.8, 0.6, -0.2])
    δβ = UXCCheck.perturbation(r.mo_coefficients[2], [-0.6, 0.8, 0.3, -0.9, 0.5, -0.4, 0.7])
    grid = build_grid(mol, bs, grid_level_spec(1))
    # tr(Vσ δPσ) against the central difference of E_xc along one spin at a time, h = 1e-4. Measured
    # differences, α and β: LDA 3.4e-12 and 2.4e-11, PBE 1.8e-11 and 1.0e-10, BLYP 1.9e-11 and 1.7e-11,
    # B3LYP 4.1e-11 and 4.6e-11; bound 3e-10.
    h = 1.0e-4
    for method in (:lda, :pbe, :blyp, :b3lyp)
        _, Vα, Vβ = UXCCheck.evaluate(method, grid, bs, Pα, Pβ)
        Ep = UXCCheck.evaluate(method, grid, bs, Pα .+ h .* δα, Pβ)[1]
        Em = UXCCheck.evaluate(method, grid, bs, Pα .- h .* δα, Pβ)[1]
        @test abs((Ep - Em) / 2h - sum(Vα .* δα)) <= 3.0e-10
        Ep = UXCCheck.evaluate(method, grid, bs, Pα, Pβ .+ h .* δβ)[1]
        Em = UXCCheck.evaluate(method, grid, bs, Pα, Pβ .- h .* δβ)[1]
        @test abs((Ep - Em) / 2h - sum(Vβ .* δβ)) <= 3.0e-10
    end
end

@testitem "uks: one electron" setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.SCF: alpha_density, beta_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, resolve_functional
    using PureXC: xc_derivatives
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    bs = build_basis(mol, "6-31g")
    r = UXCCheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    @test iszero(Pβ)
    grid = build_grid(mol, bs, grid_level_spec(1))
    n = bs.nao
    f = resolve_functional(Val(:pbe), Float64).functional
    E, Vα, Vβ = UXCCheck.evaluate(:pbe, grid, bs, Pα, Pβ)
    @test isfinite(E) && all(isfinite, Vα) && all(isfinite, Vβ)
    # A scalar loop over every point with the polarized point functions at ρβ = 0 exactly.
    b = AOBatch{Float64}(n, 1)
    Eref = Ref(0.0)
    Vαref = zeros(n, n)
    Vβref = zeros(n, n)
    for p in axes(grid.points, 2)
        evaluate_aos!(b, bs, grid.points, p:p, collect(eachindex(bs.shells)))
        φ = b.φ[1:n, 1]
        ∇φ = b.∇φ[1:n, 1, :]
        Pφ = Pα * φ
        ρ = sum(φ .* Pφ)
        g = [2 * sum(∇φ[:, c] .* Pφ) for c in 1:3]
        d = xc_derivatives(f, Val(1), (max(ρ, 0.0), 0.0), (sum(abs2, g), 0.0, 0.0))
        w = grid.weights[p]
        Eref[] += w * d.e
        h = sum(g[c] .* ∇φ[:, c] for c in 1:3)
        # α: vρα φφᵀ + 2 vσαα ∇ρα·(∇φ φᵀ + φ ∇φᵀ); β (∇ρβ = 0): vρβ φφᵀ + vσαβ ∇ρα·(…).
        Vαref .+= w .* (d.vrho[1] .* (φ * φ') .+ 2 .* d.vsigma[1] .* (h * φ' .+ φ * h'))
        Vβref .+= w .* (d.vrho[2] .* (φ * φ') .+ d.vsigma[2] .* (h * φ' .+ φ * h'))
    end
    # The reference sums the grid in Float64 in a different order. Measured |E - E_ref| 4.8e-15,
    # max |Vα - Vα_ref| 4.0e-15 and max |Vβ - Vβ_ref| 5.0e-13 (|Vβ| reaches 60); bounds 1e-14, 1e-14, 2e-12.
    @test abs(E - Eref[]) <= 1.0e-14
    @test maximum(abs.(Vα .- Vαref)) <= 1.0e-14
    @test maximum(abs.(Vβ .- Vβref)) <= 2.0e-12
end

@testitem "uks: workers and generic arrays" setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: alpha_density, beta_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using OffsetArrays: OffsetArray
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = UXCCheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    n = bs.nao
    grid = build_grid(mol, bs, grid_level_spec(0))
    E1, Vα1, Vβ1 = UXCCheck.evaluate(:pbe, grid, bs, Pα, Pβ)
    # Two workers add the batches in a different order: equal up to rounding, not bitwise.
    E2, Vα2, Vβ2 = UXCCheck.evaluate(:pbe, grid, bs, Pα, Pβ; nworkers = 2)
    @test abs(E1 - E2) <= 1.0e-13
    @test maximum(abs.(Vα1 .- Vα2)) <= 1.0e-13
    @test maximum(abs.(Vβ1 .- Vβ2)) <= 1.0e-13
    # The same results for a view and for offset arrays, through the axes.
    ws = XCWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs)
    Aα = zeros(n, n)
    Aβ = zeros(n, n)
    @test xc_energy_potential!(view(Aα, :, :), view(Aβ, :, :), ws, view(Pα, :, :), view(Pβ, :, :)) == E1
    @test Aα == Vα1 && Aβ == Vβ1
    Oα = OffsetArray(zeros(n, n), 0:(n - 1), 5:(n + 4))
    Oβ = OffsetArray(zeros(n, n), 3:(n + 2), 0:(n - 1))
    @test xc_energy_potential!(Oα, Oβ, ws, OffsetArray(Pα, 2:(n + 1), 0:(n - 1)), OffsetArray(Pβ, 0:(n - 1), 7:(n + 6))) == E1
    @test collect(Oα) == Vα1 && collect(Oβ) == Vβ1
    close(ws)
end

@testitem "uks: errors" setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    grid = build_grid(mol, bs, grid_level_spec(0))
    n = bs.nao
    ws = XCWorkspace(resolve_functional(Val(:pbe), Float64), grid, bs)
    Z = zeros(n, n)
    @test_throws "dft: Vα must be 13 × 13, got 12 × 13" xc_energy_potential!(zeros(n - 1, n), Z, ws, Z, Z)
    @test_throws "dft: Vβ must be 13 × 13, got 13 × 12" xc_energy_potential!(Z, zeros(n, n - 1), ws, Z, Z)
    @test_throws "dft: the α density matrix must be 13 × 13, got 13 × 12" xc_energy_potential!(Z, Z, ws, zeros(n, n - 1), Z)
    @test_throws "dft: the β density matrix must be 13 × 13, got 12 × 13" xc_energy_potential!(Z, Z, ws, Z, zeros(n - 1, n))
    # A negative β density that is not rounding names the spin.
    P = zeros(n, n)
    P[1, 1] = -1.0
    @test_throws "dft: β density" xc_energy_potential!(Z, Z, ws, Z, P)
    close(ws)
end

@testitem "uks: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, UXCCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: alpha_density, beta_density
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = UXCCheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    n = bs.nao
    grid = build_grid(mol, bs, grid_level_spec(0))
    for method in (:lda, :pbe), nworkers in (1, 2)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs; nworkers)
        Vα = zeros(n, n)
        Vβ = zeros(n, n)
        @test (@test_noalloc xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ)) isa Float64
        close(ws)
    end
    bs32 = build_basis(mol, "6-31g", Float32)
    grid32 = build_grid(mol, bs32, grid_level_spec(0), Float32)
    ws32 = XCWorkspace{Float32}(resolve_functional(Val(:pbe), Float32), grid32, bs32)
    Vα32 = zeros(Float32, n, n)
    Vβ32 = zeros(Float32, n, n)
    @test (@test_noalloc xc_energy_potential!(Vα32, Vβ32, ws32, Float32.(Pα), Float32.(Pβ))) isa Float32
    close(ws32)
    ws = XCWorkspace{Float64}(resolve_functional(Val(:pbe), Float64), grid, bs)
    J = typeof(ws.job)
    W = eltype(ws.job.workers)
    M = Matrix{Float64}
    sigs = Any[
        (xc_energy_potential!, (M, M, typeof(ws), M, M)),
        (DFT._xc_batch_spin!, (W, J, Int)),
        (DFT._scatter_block!, (M, W, M, DFT.AOBatch{Float64}, Int)),
        (DFT._run_job!, (typeof(ws),)),
        (DFT._reduce_potential!, (M, typeof(ws), Val{:V})),
        (DFT._reduce_potential!, (M, typeof(ws), Val{:Vβ})),
        (DFT._reduce_energy, (typeof(ws),)),
        (DFT._check_square, (M, Int, String)),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    close(ws)
end
