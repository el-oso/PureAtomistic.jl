# The density, its gradient and the kinetic-energy density on grid batches.

@testmodule DensityCheck begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: run_scf, RestrictedReference, UnrestrictedReference, HartreeFock, DirectJK, SCFOptions
    using QuantumEngine.DFT: AOBatch, AtomicGridSpec, evaluate_aos!, build_grid, grid_level_spec, density!, batch_rho

    const OPTIONS = SCFOptions(energy_tol = 1.0e-10)

    rhf(mol, name) = run_scf(RestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)
    uhf(mol, name) = run_scf(UnrestrictedReference(), mol, build_basis(mol, name), HartreeFock(DirectJK()); options = OPTIONS)

    # ∫ρ over the grid of level `level`, by the restricted method, or for the spin density `P` the
    # polarized method's spin `s`.
    function integrate(mol, bs, level::Integer, P; kw...)
        return integrate(mol, bs, grid_level_spec(level), P; kw...)
    end
    function integrate(mol, bs, spec::Union{AtomicGridSpec, AbstractDict{Int, AtomicGridSpec}}, P; s = 0, Q = P)
        g = build_grid(mol, bs, spec)
        b = AOBatch{Float64}(bs.nao, g.max_batch)
        total = 0.0
        for (r, list) in zip(g.batches, g.shell_lists)
            evaluate_aos!(b, bs, g.points, r, list)
            if iszero(s)
                density!(b, P)
                total += sum(g.weights[r] .* batch_rho(b, Val(1)))
            else
                density!(b, P, Q)
                total += sum(g.weights[r] .* view(b.ρs, s, 1:b.npts))
            end
        end
        return total
    end
end

@testitem "density: electron count" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AtomicGridSpec
    using QuantumEngine.SCF: total_density, alpha_density, beta_density
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    # Levels 1 to 4 share the L302 angular rule, whose error dominates: measured ∫ρ - 10 is 3.8e-7 at
    # level 1 and 3.7e-7 at level 3 (bounds 1e-6 and 5e-7). The radial rule and the density are
    # converged to 1e-8: with the 770-point rule at 150 radial shells the error is 8.9e-9.
    @test abs(DensityCheck.integrate(mol, bs, 1, P) - 10) <= 1.0e-6
    @test abs(DensityCheck.integrate(mol, bs, 3, P) - 10) <= 5.0e-7
    @test abs(DensityCheck.integrate(mol, bs, AtomicGridSpec(150, 770), P) - 10) <= 1.0e-8
end

@testitem "density: spin electron counts" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: alpha_density, beta_density
    mol = Fixtures.o2_triplet()
    bs = build_basis(mol, "6-31g")
    r = DensityCheck.uhf(mol, "6-31g")
    Pα = alpha_density(r)
    Pβ = beta_density(r)
    # O2 triplet: 9 α and 7 β electrons. Measured errors at level 1: -2.8e-7 (α) and 2.7e-8 (β); bound 1e-6.
    @test abs(DensityCheck.integrate(mol, bs, 1, Pα; s = 1, Q = Pβ) - 9) <= 1.0e-6
    @test abs(DensityCheck.integrate(mol, bs, 1, Pα; s = 2, Q = Pβ) - 7) <= 1.0e-6
end

@testitem "density: polarized equals restricted" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, density!, kinetic_energy_density!, batch_rho, batch_sigma, batch_tau
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    g = build_grid(mol, bs, grid_level_spec(0))
    a = AOBatch{Float64}(bs.nao, g.max_batch)
    b = AOBatch{Float64}(bs.nao, g.max_batch)
    worst_σ = Ref(0.0)
    bad_rho = Int[]
    bad_spins = Int[]
    bad_tau = Int[]
    for (i, (r, list)) in enumerate(zip(g.batches, g.shell_lists))
        evaluate_aos!(a, bs, g.points, r, list)
        evaluate_aos!(b, bs, g.points, r, list)
        density!(a, P)
        density!(b, P / 2, P / 2)
        kinetic_energy_density!(a, P)
        kinetic_energy_density!(b, P / 2, P / 2)
        # Halving P is exact, so each spin density is exactly half the total.
        2 .* batch_rho(b, Val(2))[1, :] == batch_rho(a, Val(1)) || push!(bad_rho, i)
        batch_rho(b, Val(2))[1, :] == batch_rho(b, Val(2))[2, :] || push!(bad_spins, i)
        2 .* batch_tau(b, Val(2))[1, :] == batch_tau(a, Val(1)) || push!(bad_tau, i)
        s1 = batch_sigma(a, Val(1))
        for k in 1:3
            worst_σ[] = max(worst_σ[], maximum(abs.(4 .* batch_sigma(b, Val(2))[k, :] .- s1) ./ max.(s1, floatmin()) ./ eps()))
        end
    end
    @test isempty(bad_rho)
    @test isempty(bad_spins)
    @test isempty(bad_tau)
    # σ_αα = |∇ρ/2|² is σ/4 up to the rounding of the squares. Measured largest: 0 (scaling by 2 is exact); bound 2 eps.
    @test worst_σ[] <= 2
end

@testitem "density: gradient" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, density!, batch_rho, batch_gradient, batch_sigma
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    g = build_grid(mol, bs, grid_level_spec(0))
    r = g.batches[2]
    list = collect(1:length(bs.shells))
    pts = g.points[:, r]
    b = AOBatch{Float64}(bs.nao, length(r))
    evaluate_aos!(b, bs, pts, 1:length(r), list)
    density!(b, P)
    grad = copy(batch_gradient(b, Val(1)))
    σ = copy(batch_sigma(b, Val(1)))
    # The spin gradient is 3 × 2 × npts; with Pα = Pβ = P/2 (halving is exact) the two spin gradients
    # add up to the restricted one, summed in another order: within 8 eps.
    bp = AOBatch{Float64}(bs.nao, length(r))
    evaluate_aos!(bp, bs, pts, 1:length(r), list) # noidiom
    density!(bp, P / 2, P / 2)
    gs = batch_gradient(bp, Val(2))
    @test size(gs) == (3, 2, length(r))
    @test all(isapprox.(gs[:, 1, :] .+ gs[:, 2, :], grad; rtol = 8 * eps()))
    # Against a central difference of ρ with h = 1e-5 (error O(h²) = 1e-10 times the third derivative).
    # Measured largest absolute difference: 3.5e-9; bound 1e-8.
    h = 1.0e-5
    worst = Ref(0.0)
    for c in 1:3
        d = zeros(3, length(r))
        d[c, :] .= h
        evaluate_aos!(b, bs, pts .+ d, 1:length(r), list)
        density!(b, P)
        ρp = copy(batch_rho(b, Val(1)))
        evaluate_aos!(b, bs, pts .- d, 1:length(r), list)
        density!(b, P)
        ρm = copy(batch_rho(b, Val(1)))
        worst[] = max(worst[], maximum(abs, (ρp .- ρm) ./ 2h .- grad[c, :]))
    end
    @test worst[] <= 1.0e-8
    # σ is the sum of the squares of the three components, in another order of summation: within 2 eps.
    @test maximum(abs.(σ .- vec(sum(abs2, grad; dims = 1))) ./ σ) <= 2 * eps()
end

@testitem "density: tau" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, kinetic_energy_density!, batch_tau, ao_gradient
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = DensityCheck.rhf(mol, "6-31g")
    P = total_density(r)
    C = r.mo_coefficients[1]
    occ = r.occupations[1]
    g = build_grid(mol, bs, grid_level_spec(0))
    # τ = ½ Σ_i occ_i |∇ψ_i|², from the orbitals, against ½ Σ_μν P_μν ∇φ_μ·∇φ_ν. Relative to the sum
    # of the absolute terms of the orbital sum. Measured largest: 5.4 eps; bound 8 eps.
    worst = Ref(0.0)
    for (rg, list) in zip(g.batches[1:6], g.shell_lists[1:6])
        b = AOBatch{Float64}(bs.nao, g.max_batch)
        evaluate_aos!(b, bs, g.points, rg, list)
        kinetic_energy_density!(b, P)
        ref = zeros(b.npts)
        scale = zeros(b.npts)
        for c in 1:3
            Cb = C[b.idx[1:b.nφ], :]
            grad_ψ = Cb' * ao_gradient(b, c)
            for i in axes(grad_ψ, 1), p in axes(grad_ψ, 2)
                t = occ[i] * grad_ψ[i, p]^2 / 2
                ref[p] += t
                scale[p] += abs(t)
            end
        end
        worst[] = max(worst[], maximum(abs.(batch_tau(b, Val(1)) .- ref) ./ max.(scale, floatmin()) ./ eps()))
    end
    @test worst[] <= 8
end

@testitem "density: negative rounding" setup = [Fixtures] begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Errors: NumericalError
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, density!, kinetic_energy_density!, batch_rho, batch_tau
    # Two identical s functions: ρ = P11 φ² + P22 φ² + 2 P12 φ², so P = s diag(1, -1-ε) gives
    # ρ = -s ε φ², the rounding of cancelling terms for a tiny ε and not for a large one.
    sh(off) = Shell([0.0, 0.0, 0.0], 1, 0, [1.0], [1.0], off)
    bs = BasisSet([sh(0), sh(1)], 2, "dup")
    pts = reshape([0.3, 0.2, 0.1], 3, 1)
    b = AOBatch{Float64}(2, 1)
    evaluate_aos!(b, bs, pts, 1:1, [1, 2])
    φ = b.φ[1, 1]
    function ρ_for(ε, target)
        s = target / (ε * φ^2)
        density!(b, [s 0; 0 -s * (1 + ε)])
        return batch_rho(b, Val(1))[1]
    end
    # ρ = -1e-18 for ε = 1e-14: the rounding of the sum is 4% of it and the bound (16 nφ eps Σ|Pφφ| = 1.4 ρ) admits it, so it is set to 0.
    ρ_for(1.0e-14, 1.0e-18)
    @test batch_rho(b, Val(1))[1] == 0
    @test density!(b, [0.0 0; 0 0]) === b
    # ρ = -1e-6 is not rounding.
    @test_throws NumericalError ρ_for(1.0e-3, 1.0e-6)
    @test_throws "dft: density" ρ_for(1.0e-3, 1.0e-6)
    @test_throws "at grid point 1 is negative beyond the rounding bound" ρ_for(1.0e-3, 1.0e-6)
    # The grid point is named by its index in the grid.
    evaluate_aos!(b, bs, [0.0 0.3 0.1; 0.0 0.2 0.1; 0.0 0.1 0.1], 2:2, [1, 2])
    @test_throws "at grid point 2 is" density!(b, [1.0 0; 0 -2.0])
    # The polarized method names the spin, and sets the small negative one to 0.
    @test_throws "β density" density!(b, [1.0 0; 0 1.0], [1.0 0; 0 -2.0])
    ε = 1.0e-14
    density!(b, [1.0 0; 0 1.0], [1.0 0; 0 -1 - ε])
    @test b.ρs[2, 1] == 0 && b.ρs[1, 1] > 0
    # The same for τ: ½|∇φ|² is positive, so a negative P22 makes τ negative.
    evaluate_aos!(b, bs, pts, 1:1, [1, 2])
    kinetic_energy_density!(b, [1.0 0; 0 -1 - ε])
    @test batch_tau(b, Val(1))[1] == 0
    @test_throws "dft: kinetic-energy density" kinetic_energy_density!(b, [1.0 0; 0 -2.0])
    kinetic_energy_density!(b, [1.0 0; 0 1.0], [1.0 0; 0 -1 - ε])
    @test b.τs[2, 1] == 0 && b.τs[1, 1] > 0
    @test_throws "β kinetic-energy density" kinetic_energy_density!(b, [1.0 0; 0 1.0], [1.0 0; 0 -2.0])
end

@testitem "density: generic" setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using QuantumEngine.SCF: total_density
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, build_grid, grid_level_spec, density!, kinetic_energy_density!
    using OffsetArrays: OffsetArray
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    P = total_density(DensityCheck.rhf(mol, "6-31g"))
    g = build_grid(mol, bs, grid_level_spec(0))
    r = g.batches[3]
    list = g.shell_lists[3]
    function fields(Q, Q2 = Q)
        b = AOBatch{Float64}(bs.nao, g.max_batch)
        evaluate_aos!(b, bs, g.points, r, list)
        density!(b, Q)
        kinetic_energy_density!(b, Q)
        density!(b, Q, Q2)
        kinetic_energy_density!(b, Q, Q2)
        return (copy(b.ρ), copy(b.σ), copy(b.gρ), copy(b.τ), copy(b.ρs), copy(b.σs), copy(b.τs), copy(b.gρs))
    end
    ref = fields(P)
    @test fields(view(P, :, :)) == ref
    @test fields(OffsetArray(P, 0:(bs.nao - 1), 5:(bs.nao + 4))) == ref
    @test fields(view(P, 1:bs.nao, :), OffsetArray(P, 0:(bs.nao - 1), 0:(bs.nao - 1))) == ref
    @test fields(Matrix(transpose(P))) == ref
end

@testitem "density: errors" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, density!, kinetic_energy_density!, batch_rho, batch_sigma
    mol = Fixtures.water()
    bs = build_basis(mol, "sto-3g")
    pts = reshape([0.3, 0.2, 0.1], 3, 1)
    b = AOBatch{Float64}(bs.nao, 1)
    evaluate_aos!(b, bs, pts, 1:1, [1, 2])
    @test_throws "dft: the density matrix must be 7 × 7, got 6 × 6" density!(b, zeros(6, 6))
    @test_throws "dft: the density matrix must be 7 × 7, got 7 × 6" kinetic_energy_density!(b, zeros(7, 6))
    b0 = AOBatch{Float64}(bs.nao, 1; derivatives = 0)
    evaluate_aos!(b0, bs, pts, 1:1, [1, 2])
    @test_throws "dft: density! needs the AO gradients, but the batch was built with derivatives = 0" density!(b0, zeros(7, 7))
    @test_throws "dft: kinetic_energy_density! needs the AO gradients" kinetic_energy_density!(b0, zeros(7, 7), zeros(7, 7))
    # A batch with second derivatives carries the gradients, so the densities agree with a first-derivative batch.
    b1 = AOBatch{Float64}(bs.nao, 1)
    b2 = AOBatch{Float64}(bs.nao, 1; derivatives = 2)
    evaluate_aos!(b1, bs, pts, 1:1, [1, 2])
    evaluate_aos!(b2, bs, pts, 1:1, [1, 2])
    P7 = [1 / (i + j) for i in 1:7, j in 1:7]
    density!(b1, P7)
    density!(b2, P7)
    @test batch_rho(b2, Val(1)) == batch_rho(b1, Val(1))
    @test batch_sigma(b2, Val(1)) == batch_sigma(b1, Val(1))
end

@testitem "density: kernels hold the StrictMode policy" tags = [:checks] setup = [Fixtures, DensityCheck] begin
    using QuantumEngine: build_basis
    using LinearAlgebra: I
    using QuantumEngine.DFT: DFT, AOBatch, evaluate_aos!, density!, kinetic_energy_density!, batch_rho, batch_sigma, batch_tau, batch_gradient
    using StrictModeTest: test_signatures, @test_noalloc
    mol = Fixtures.water()
    for T in (Float64, Float32)
        bs = build_basis(mol, "6-31g", T)
        pts = T[0.3 -0.2; 0.2 0.5; 0.1 0.4]
        b = AOBatch{T}(bs.nao, 2)
        evaluate_aos!(b, bs, pts, 1:2, collect(1:length(bs.shells)))
        P = Matrix{T}(I(bs.nao)) ./ 4
        Q = view(P, :, :)
        @test (@test_noalloc density!(b, P)) === b
        @test (@test_noalloc density!(b, P, P)) === b
        @test (@test_noalloc density!(b, Q, Q)) === b
        @test (@test_noalloc kinetic_energy_density!(b, P)) === b
        @test (@test_noalloc kinetic_energy_density!(b, P, P)) === b
        M = Matrix{T}
        B = AOBatch{T}
        V = Vector{T}
        sigs = Any[
            (density!, (B, M)), (density!, (B, M, M)), (density!, (B, SubArray{T, 2, M, Tuple{Base.Slice{Base.OneTo{Int}}, Base.Slice{Base.OneTo{Int}}}, true}, M)),
            (kinetic_energy_density!, (B, M)), (kinetic_energy_density!, (B, M, M)),
            (DFT._gather_density_matrix!, (B, M)), (DFT._check_gradients, (B, String)),
            (DFT._apply_density_matrix!, (B, SubArray{T, 2, M, Tuple{UnitRange{Int}, UnitRange{Int}}, false})),
            (DFT._density_pass!, (V, Matrix{T}, B)), (DFT._tau_pass!, (V, B)),
            (DFT._abs_form, (B, M, Int)), (DFT._abs_form_gradient, (B, Int)),
            (DFT._rounding_scale, (B, Val{:density}, Int)), (DFT._rounding_scale, (B, Val{:tau}, Int)),
            (DFT._clip_negative!, (V, B, Val{:density})), (DFT._clip_negative!, (M, Int, B, Val{:tau})),
            (DFT._what, (Val{:density}, Int)), (DFT._what, (Val{:tau}, Int)),
            (DFT._spin_density!, (B, M, Int)), (DFT._spin_tau!, (B, M, Int)),
            (batch_rho, (B, Val{1})), (batch_rho, (B, Val{2})), (batch_sigma, (B, Val{1})), (batch_sigma, (B, Val{2})),
            (batch_tau, (B, Val{1})), (batch_tau, (B, Val{2})), (batch_gradient, (B, Val{1})), (batch_gradient, (B, Val{2})),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
    end
end

# Far from the molecule the Float32 squares of the spin gradients underflow before their product
# does, which would leave σαβ above √(σαα σββ); the polarized density bounds it.
@testitem "density: spin σαβ stays within its bound under underflow" setup = [Fixtures] begin
    using QuantumEngine: build_basis
    using LinearAlgebra: I
    using QuantumEngine.DFT: AOBatch, evaluate_aos!, density!, batch_sigma
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g", Float32)
    n = 4000
    pts = zeros(Float32, 3, n)
    pts[1, :] .= Float32(8) .+ Float32(0.01) .* Float32.(0:(n - 1))
    b = AOBatch{Float32}(bs.nao, n)
    evaluate_aos!(b, bs, pts, 1:n, collect(1:length(bs.shells)))
    P = Matrix{Float32}(I(bs.nao)) ./ 4
    density!(b, P, 0.7f0 .* P)
    σ = batch_sigma(b, Val(2))
    @test all(p -> abs(σ[2, p]) <= sqrt(σ[1, p]) * sqrt(σ[3, p]) * (1 + 8 * eps(Float32)), 1:n)
    # Points where the squares underflow: the regime this item exists for.
    @test count(p -> σ[1, p] > 0 && iszero(σ[3, p]), 1:n) > 0
end
