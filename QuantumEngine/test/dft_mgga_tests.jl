# The meta-GGA exchange-correlation energy and potential: the τ term, τ's convention and TPSS.

@testmodule MGGACheck begin
    using LinearAlgebra: Diagonal
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: XCWorkspace, resolve_functional, xc_energy_potential!

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    rhf(mol, name) = run_scf(RestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)
    uhf(mol, name) = run_scf(UnrestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)

    # E_xc and V of `method` for the closed-shell `P` on `grid`.
    function evaluate(method, grid, bs, P)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        try
            V = zeros(bs.nao, bs.nao)
            return xc_energy_potential!(V, ws, P), V
        finally
            close(ws)
        end
    end

    # E_xc, Vα and Vβ of `method` for `Pα` and `Pβ` on `grid`.
    function evaluate(method, grid, bs, Pα, Pβ)
        ws = XCWorkspace{Float64}(resolve_functional(Val(method), Float64), grid, bs)
        try
            Vα = zeros(bs.nao, bs.nao)
            Vβ = zeros(bs.nao, bs.nao)
            return xc_energy_potential!(Vα, Vβ, ws, Pα, Pβ), Vα, Vβ
        finally
            close(ws)
        end
    end

    # A reweighting of the first `length(d)` occupied orbitals: P ± h δP stays positive
    # semi-definite for h < 1, so no density goes negative.
    perturbation(C, d) = (Ck = C[:, axes(d, 1)]; Ck * Diagonal(d) * Ck')
end

@testitem "mgga: tau term" setup = [Fixtures, MGGACheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density, alpha_density, beta_density
    using QuantumEngine.DFT: build_grid, grid_level_spec
    # Restricted: tr(V δP) against the central difference of E_xc[P + h δP], h = 1e-4. Measured 2.2e-9
    # (2.1e-7 at h = 1e-3: the O(h²) of the difference); the τ term alone moves tr(V δP) by 0.29, so
    # a potential without it misses by eight orders of magnitude more than the bound, 3e-9.
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = MGGACheck.rhf(mol, "6-31g")
    P = total_density(r)
    δ = 2 .* MGGACheck.perturbation(r.mo_coefficients[1], [1.0, -0.7, 0.4, 0.9, -0.3])
    grid = build_grid(mol, bs, grid_level_spec(1))
    h = 1.0e-4
    _, V = MGGACheck.evaluate(:tpss, grid, bs, P)
    Ep, _ = MGGACheck.evaluate(:tpss, grid, bs, P .+ h .* δ)
    Em, _ = MGGACheck.evaluate(:tpss, grid, bs, P .- h .* δ)
    @test abs((Ep - Em) / 2h - sum(V .* δ)) <= 3.0e-9
    # Unrestricted, one spin at a time on the O2 triplet UHF density. Measured α 3.5e-11, β 8.2e-12;
    # bound 3e-10, as for the GGAs.
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = MGGACheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    δα = MGGACheck.perturbation(r.mo_coefficients[1], [1.0, -0.7, 0.4, 0.9, -0.3, 0.5, -0.8, 0.6, -0.2])
    δβ = MGGACheck.perturbation(r.mo_coefficients[2], [-0.6, 0.8, 0.3, -0.9, 0.5, -0.4, 0.7])
    grid = build_grid(mol, bs, grid_level_spec(1))
    _, Vα, Vβ = MGGACheck.evaluate(:tpss, grid, bs, Pα, Pβ)
    Ep = MGGACheck.evaluate(:tpss, grid, bs, Pα .+ h .* δα, Pβ)[1]
    Em = MGGACheck.evaluate(:tpss, grid, bs, Pα .- h .* δα, Pβ)[1]
    @test abs((Ep - Em) / 2h - sum(Vα .* δα)) <= 3.0e-10
    Ep = MGGACheck.evaluate(:tpss, grid, bs, Pα, Pβ .+ h .* δβ)[1]
    Em = MGGACheck.evaluate(:tpss, grid, bs, Pα, Pβ .- h .* δβ)[1]
    @test abs((Ep - Em) / 2h - sum(Vβ .* δβ)) <= 3.0e-10
end

@testitem "mgga: tau convention" setup = [Fixtures, MGGACheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, density!, kinetic_energy_density!, batch_tau, build_grid, grid_level_spec
    # PureXC's τ is ½ Σ_i n_i |∇ψ_i|². The oracle sums τ_raw = Σ_μν P_μν ∇φ_μ·∇φ_ν = Σ_i n_i |∇ψ_i|²
    # and hands ½ τ_raw to its functional: the same quantity, which `kinetic_energy_density!` fills
    # with no further factor. Checked at one point of water's grid, off the nuclei.
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = MGGACheck.rhf(mol, "6-31g")
    P = total_density(r)
    grid = build_grid(mol, bs, grid_level_spec(1))
    p = size(grid.points, 2) ÷ 3
    b = AOBatch{Float64}(bs.nao, 1)
    evaluate_aos!(b, bs, grid.points, p:p, collect(eachindex(bs.shells)))
    density!(b, P)
    kinetic_energy_density!(b, P)
    τ = batch_tau(b, Val(1))[1]
    ∇φ = b.∇φ[1:bs.nao, 1, :]
    C = r.mo_coefficients[1]
    orbital = sum(2 * sum(abs2, ∇φ' * C[:, i]) for i in 1:5) / 2
    raw = sum(∇φ[:, c]' * P * ∇φ[:, c] for c in 1:3)
    @test τ > 0
    # Sums of positive terms of about nao² products: 8 eps relative, as for τ against the orbital sum.
    @test abs(τ - orbital) <= 8 * eps() * orbital
    @test abs(τ - raw / 2) <= 8 * eps() * τ
    # The polarized τ of each spin is ½ Σ |∇ψ|² over that spin's orbitals: half of τ for a closed shell.
    kinetic_energy_density!(b, P ./ 2, P ./ 2)
    τs = batch_tau(b, Val(2))
    @test τs[1, 1] == τs[2, 1]
    @test abs(τs[1, 1] - τ / 2) <= 8 * eps() * τ
end

@testitem "mgga: closed shell equals restricted" setup = [Fixtures, MGGACheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(MGGACheck.rhf(mol, "6-31g"))
    grid = build_grid(mol, bs, grid_level_spec(1))
    E, V = MGGACheck.evaluate(:tpss, grid, bs, P)
    Eu, Vα, Vβ = MGGACheck.evaluate(:tpss, grid, bs, P ./ 2, P ./ 2)
    # Measured: the energies agree exactly, Vα == Vβ, and |Vα - V| is at most 0.15 eps max|V|.
    @test abs(E - Eu) <= 4 * eps() * abs(E)
    @test Vα == Vβ
    @test maximum(abs.(Vα .- V)) <= 4 * eps() * maximum(abs.(V))
end

@testitem "registry: tpss" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: available_functionals, resolve_functional, build_grid, grid_level_spec, XCWorkspace
    using PureXC: tpss
    @test :tpss in available_functionals()
    spec = resolve_functional(Val(:tpss))
    @test spec.functional === tpss()
    @test spec.family === :mgga
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    ws = XCWorkspace(spec, build_grid(mol, bs, grid_level_spec(0)), bs)
    @test ws.spec.name === :tpss
    close(ws)
end

@testitem "mgga: generic" setup = [Fixtures, MGGACheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(MGGACheck.rhf(mol, "6-31g"))
    n = bs.nao
    grid = build_grid(mol, bs, grid_level_spec(0))
    ws = XCWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs)
    V0 = zeros(n, n)
    E0 = xc_energy_potential!(V0, ws, P)
    Vv = zeros(n, n)
    @test xc_energy_potential!(view(Vv, :, :), ws, view(P, :, :)) == E0
    @test Vv == V0
    VO = OffsetArray(zeros(n, n), 0:(n - 1), 5:(n + 4))
    @test xc_energy_potential!(VO, ws, OffsetArray(P, 3:(n + 2), 0:(n - 1))) == E0
    @test collect(VO) == V0
    Aα = zeros(n, n)
    Aβ = zeros(n, n)
    Eu = xc_energy_potential!(Aα, Aβ, ws, P ./ 2, P ./ 2)
    Oα = OffsetArray(zeros(n, n), 0:(n - 1), 5:(n + 4))
    Oβ = OffsetArray(zeros(n, n), 3:(n + 2), 0:(n - 1))
    @test xc_energy_potential!(Oα, Oβ, ws, OffsetArray(P ./ 2, 2:(n + 1), 0:(n - 1)), view(P ./ 2, :, :)) == Eu
    @test collect(Oα) == Aα && collect(Oβ) == Aβ
    close(ws)
    # A Float32 grid and workspace: the energy within the precision of the weights.
    bs32 = build_basis(mol, "6-31g", Float32)
    g32 = build_grid(mol, bs32, grid_level_spec(0), Float32)
    ws32 = XCWorkspace{Float32}(resolve_functional(Val(:tpss), Float32), g32, bs32)
    V32 = zeros(Float32, n, n)
    E32 = xc_energy_potential!(V32, ws32, Float32.(P))
    # Measured |E32 - E64| 1.3e-6 against the bound of the PBE item, 1e-5 (about 9 eps(Float32) |E|);
    # max |V32 - V64| 3.7e-7, 0.94 eps(Float32) max|V|, against a bound of 8 eps(Float32) max|V|.
    @test abs(E32 - E0) <= 1.0e-5
    @test maximum(abs.(V32 .- V0)) <= 8 * eps(Float32) * maximum(abs.(V0))
    close(ws32)
end

@testitem "mgga: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, MGGACheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density, alpha_density, beta_density
    using QuantumEngine.DFT: DFT, build_grid, grid_level_spec, resolve_functional, XCWorkspace, xc_energy_potential!
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = MGGACheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    P = Pα .+ Pβ
    n = bs.nao
    grid = build_grid(mol, bs, grid_level_spec(0))
    for nworkers in (1, 2)
        ws = XCWorkspace{Float64}(resolve_functional(Val(:tpss), Float64), grid, bs; nworkers)
        V = zeros(n, n)
        Vβ = zeros(n, n)
        @test (@test_noalloc xc_energy_potential!(V, ws, P)) isa Float64
        @test (@test_noalloc xc_energy_potential!(V, Vβ, ws, Pα, Pβ)) isa Float64
        close(ws)
    end
    bs32 = build_basis(mol, "6-31g", Float32)
    grid32 = build_grid(mol, bs32, grid_level_spec(0), Float32)
    ws32 = XCWorkspace{Float32}(resolve_functional(Val(:tpss), Float32), grid32, bs32)
    V32 = zeros(Float32, n, n)
    Vβ32 = zeros(Float32, n, n)
    @test (@test_noalloc xc_energy_potential!(V32, ws32, Float32.(P))) isa Float32
    @test (@test_noalloc xc_energy_potential!(V32, Vβ32, ws32, Float32.(Pα), Float32.(Pβ))) isa Float32
    close(ws32)
    sigs = Any[]
    for T in (Float64, Float32)
        g = T === Float64 ? grid : grid32
        b = T === Float64 ? bs : bs32
        ws = XCWorkspace{T}(resolve_functional(Val(:tpss), T), g, b)
        J = typeof(ws.job)
        W = eltype(ws.job.workers)
        M = Matrix{T}
        O = typeof(DFT._output_views(ws.job.workers[1].out, 1))
        Ou = typeof(DFT._output_views(ws.job.workers[1].outu, 1))
        F = typeof(ws.spec.functional)
        AB = DFT.AOBatch{T}
        append!(
            sigs, Any[
                (xc_energy_potential!, (M, typeof(ws), M)),
                (xc_energy_potential!, (M, M, typeof(ws), M, M)),
                (DFT._xc_batch!, (W, J, Int)),
                (DFT._xc_batch_spin!, (W, J, Int)),
                (DFT._scatter_block!, (M, W, M, DFT.AOBatch{T}, Int, Int, Val{:mgga})),
                (DFT._tau_block!, (W, DFT.AOBatch{T}, Int, Int, Val{:mgga})),
                (DFT._tau_weight!, (W, O, Int, T, Val{:mgga})),
                (DFT._tau_weight!, (W, Ou, Int, T, Val{:mgga})),
                (DFT._tau!, (DFT.AOBatch{T}, M, Val{:mgga})),
                (DFT._tau!, (DFT.AOBatch{T}, M, M, Val{:mgga})),
                (DFT._xc_outputs, (F, AB, Val{:mgga})),
                (DFT._xc_outputs_spin, (F, AB, Val{:mgga})),
                (DFT._xc_eval!, (O, F, AB, Val{:mgga}, Val{1})),
                (DFT._xc_eval!, (Ou, F, AB, Val{:mgga}, Val{2})),
                (DFT._vsigma, (O, Int, Val{:mgga})),
                (DFT._vsigma3, (Ou, Int, Val{:mgga})),
                (DFT._tau!, (AB, M, Val{:gga})),
                (DFT._tau!, (AB, M, M, Val{:gga})),
                (DFT._tau_weight!, (W, O, Int, T, Val{:gga})),
                (DFT._tau_block!, (W, AB, Int, Int, Val{:gga})),
                (DFT._output_views, (typeof(ws.job.workers[1].out), Int)),
                (DFT._xc_worker, (Type{T}, typeof(ws.spec.functional), Int, Int)),
            ]
        )
        close(ws)
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

# TPSS against NWChem 7.3.1 (test/reference/dft/energies.toml) and against the oracle's capture, as
# the GGA items of dft_ks_reference_tests.jl. Measured QE - NWChem for water: +4.9e-9 Ha at L770 and
# +7.2e-8 Ha on the matched level-1 grid; for the O2 triplet -2.9e-9 Ha and +8.0e-8 Ha; bound 1e-7 each.
# QE - oracle capture: +4.1e-7 Ha at level 1 (the oracle's AO screening defect, as for the GGAs),
# bound 5e-7, class (c).
@testitem "ks: water tpss reference" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec
    d = KSReference.ks_energy(Fixtures.water(), :tpss, AtomicGridSpec(150, 770)) - KSReference.energy("limit", "tpss")
    println("ks: water tpss, E_QE - E_NWChem at L770 = $d")
    @test abs(d) <= 1.0e-7
    m = KSReference.ks_energy(Fixtures.water(), :tpss, grid_level_spec(1)) - KSReference.energy("matched", "tpss")
    println("ks: matched grid tpss, E_QE - E_NWChem = $m")
    @test abs(m) <= 1.0e-7
end

@testitem "ks: o2 tpss reference" setup = [Fixtures, KSReference] begin
    using QuantumEngine.DFT: AtomicGridSpec, grid_level_spec
    d = KSReference.ks_energy(Fixtures.o2_triplet(), :tpss, AtomicGridSpec(150, 770)) - KSReference.energy("limit", "o2_tpss")
    println("ks: o2 tpss, E_QE - E_NWChem at L770 = $d")
    @test abs(d) <= 1.0e-7
    m = KSReference.ks_energy(Fixtures.o2_triplet(), :tpss, grid_level_spec(1)) - KSReference.energy("matched", "o2_tpss")
    println("ks: matched grid o2 tpss, E_QE - E_NWChem = $m")
    @test abs(m) <= 1.0e-7
end

@testitem "ks: water tpss oracle capture" setup = [Fixtures, Screen, OracleHarness] begin
    r = Screen.run_ks(Fixtures.water(), :tpss)
    cap = OracleHarness.reference("water_tpss_631g_1e10", "total_energy")
    println("ks: oracle water_tpss: QE - capture = $(r.energy - cap)")
    @test abs(r.energy - cap) <= 5.0e-7
    @test_throws "known oracle defect" OracleHarness.tolerance("water_tpss_631g_1e10", "total_energy")
end
