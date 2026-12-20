# The result type and the energy-weighted density of `Gradients`, and the prefix of its errors.

@testmodule WeightedCheck begin
    using Random: Xoshiro

    # Random orbitals of `nao` functions, one per occupation of `occ`, with sorted random energies.
    function orbitals(nao, occ, seed)
        rng = Xoshiro(seed)
        return randn(rng, nao, length(occ)), sort(randn(rng, length(occ))), collect(Float64, occ)
    end

    # Σ_i n_i ε_i C_i C_iᵀ term by term.
    direct(C, ε, occ) = sum(occ[i] * ε[i] * C[:, i] * C[:, i]' for i in eachindex(occ))

    # Five doubly occupied orbitals of seven.
    const CLOSED = (2, 2, 2, 2, 2, 0, 0)
end

@testitem "gradient result" begin
    using QuantumEngine.Gradients: GradientResult, GRADIENT_COMPONENTS
    for T in (Float64, Float32)
        r = GradientResult{T}(4)
        @test r.total == zeros(T, 3, 4)
        @test r.total isa Matrix{T}
        @test keys(r.components) == GRADIENT_COMPONENTS == (:nuclear, :one_electron, :pulay, :two_electron, :xc, :xc_weight)
        @test all(c -> c isa Matrix{T} && c == zeros(T, 3, 4), r.components)
        @test isconcretetype(typeof(r))
        # Every component is a matrix of its own.
        @test allunique(map(objectid, (r.total, r.components...)))
    end
    @test size(GradientResult{Float64}(0).total) == (3, 0)
end

@testitem "energy weighted density" setup = [WeightedCheck] begin
    using QuantumEngine.Gradients: energy_weighted_density!
    # Against the term-by-term sum, class (b): each entry sums the occupied terms, each of a few
    # roundings, so the bound is 4 nocc eps times the sum of their magnitudes. Measured largest
    # |W − W_direct|: 8.9e-16 over the three cases, at most 0.05 of the bound.
    # Closed shell, one spin channel, and smeared occupations.
    for (o, n) in ((WeightedCheck.CLOSED, 10), ((1, 1, 1, 1, 1, 0, 0), 5), ((2, 2, 2, 1.5, 0.375, 0.125, 0), 8))
        C, ε, occ = WeightedCheck.orbitals(8, o, 11)
        W = fill(NaN, 8, 8)
        X = zeros(8, 14)
        @test energy_weighted_density!(W, X, C, ε, occ, n) === W
        S = WeightedCheck.direct(abs.(C), abs.(ε), occ)
        @test all(abs.(W - WeightedCheck.direct(C, ε, occ)) .<= 4 * count(!iszero, occ) * eps(Float64) .* S)
    end
    # The occupations must sum to the electron count within 2 γ_8 n ≈ 2 · 8 eps · 10 = 160 eps.
    C, ε, occ = WeightedCheck.orbitals(8, WeightedCheck.CLOSED, 12)
    W, X = zeros(8, 8), zeros(8, 14)
    @test_throws "gradients: the occupations sum to 10.0, not the electron count 8" energy_weighted_density!(W, X, C, ε, occ, 8)
    occ[1] += 60 * eps(Float64)
    @test energy_weighted_density!(W, X, C, ε, occ, 10) === W
    occ[1] += 150 * eps(Float64)
    @test_throws ArgumentError energy_weighted_density!(W, X, C, ε, occ, 10)
    # No occupied orbital: W is zero.
    @test energy_weighted_density!(fill(NaN, 8, 8), zeros(8, 0), C, ε, zeros(7), 0) == zeros(8, 8)
end

# Smeared occupations from `SCF.occupations!` on a spectrum where the Fermi-level bisection alone
# misses the electron count by 142 n eps, above the 82 n eps of the check (40 orbitals, 6 electrons,
# w = 0.001): the check accepts them, and rejects them against another count.
@testitem "energy weighted density: smeared SCF occupations" begin
    using QuantumEngine.Gradients: energy_weighted_density!
    using QuantumEngine.SCF: EigenWorkspace, SCFOptions, occupations!
    using Random: Xoshiro
    rng = Xoshiro(94)
    ε = sort(randn(rng, 40))
    nelec = 2 * rand(rng, 1:39)
    @test nelec == 6
    occ = zeros(40)
    occupations!(occ, ε, nelec, 2, SCFOptions(smearing = :fermi_dirac, smearing_width = 0.001), EigenWorkspace{Float64}(40))
    C = randn(Xoshiro(1), 40, 40)
    W, X = zeros(40, 40), zeros(40, 80)
    @test energy_weighted_density!(W, X, C, ε, occ, nelec) === W
    @test_throws ArgumentError energy_weighted_density!(W, X, C, ε, occ, nelec + 2)
end

@testitem "energy weighted density: Float32" setup = [WeightedCheck] begin
    using QuantumEngine.Gradients: energy_weighted_density!
    # Class (c) against Float64. Measured largest |W32 − W64| / max|W64|: 6.6e-8 (0.56 eps(Float32)); pin 4 eps(Float32).
    C, ε, occ = WeightedCheck.orbitals(8, WeightedCheck.CLOSED, 13)
    W = energy_weighted_density!(zeros(8, 8), zeros(8, 14), C, ε, occ, 10)
    W32 = energy_weighted_density!(zeros(Float32, 8, 8), zeros(Float32, 8, 14), Float32.(C), Float32.(ε), Float32.(occ), 10)
    @test eltype(W32) == Float32
    @test maximum(abs, W32 - W) / maximum(abs, W) <= 4 * eps(Float32)
end

@testitem "energy weighted density: generic arrays" setup = [WeightedCheck] begin
    using QuantumEngine.Gradients: energy_weighted_density!
    using OffsetArrays: OffsetArray, OffsetVector
    C, ε, occ = WeightedCheck.orbitals(8, WeightedCheck.CLOSED, 14)
    # An empty orbital between occupied ones.
    occ[3], occ[6] = 0.0, 2.0
    W0 = energy_weighted_density!(zeros(8, 8), zeros(8, 14), C, ε, occ, 10)
    Cb = zeros(10, 9)
    Cb[2:9, 2:8] = C
    eb, ob = zeros(9), zeros(9)
    eb[2:8], ob[2:8] = ε, occ
    Wb = zeros(9, 9)
    energy_weighted_density!(view(Wb, 1:8, 2:9), zeros(8, 14), view(Cb, 2:9, 2:8), view(eb, 2:8), view(ob, 2:8), 10)
    @test Wb[1:8, 2:9] == W0
    @test energy_weighted_density!(zeros(8, 8), zeros(8, 14), OffsetArray(C, 0:7, -3:3), OffsetVector(ε, -3:3), OffsetVector(occ, -3:3), 10) == W0
    @test_throws ArgumentError energy_weighted_density!(OffsetArray(zeros(8, 8), 0:7, 0:7), zeros(8, 14), C, ε, occ, 10)
end

@testitem "errors: gradients prefix" setup = [Fixtures] begin
    using QuantumEngine.Gradients: GradientResult, nuclear_repulsion_gradient!, energy_weighted_density!
    # Every ArgumentError and DimensionMismatch of `Gradients` starts with `gradients: `.
    water = Fixtures.water()
    C, ε, occ = randn(4, 3), randn(3), [2.0, 0.0, 0.0]
    nt = (nuclear = zeros(3, 2), one_electron = zeros(3, 3))
    bad_type = Int[]
    bad_prefix = Int[]
    for (idx, f) in enumerate((
            () -> GradientResult{Float64}(-1),
            () -> GradientResult{Float64, typeof(nt)}(zeros(3, 2), nt),
            () -> GradientResult{Float64, typeof(nt)}(zeros(2, 2), nt),
            () -> nuclear_repulsion_gradient!(zeros(3, 2), water),
            () -> nuclear_repulsion_gradient!(zeros(4, 3), QuantumEngine.Molecule([water.atoms; water.atoms[1]])),
            () -> energy_weighted_density!(zeros(4, 4), zeros(4, 6), C, ε, occ, 1),
            () -> energy_weighted_density!(zeros(4, 4), zeros(4, 6), C, randn(2), occ, 2),
            () -> energy_weighted_density!(zeros(3, 4), zeros(4, 6), C, ε, occ, 2),
            () -> energy_weighted_density!(zeros(4, 4), zeros(4, 1), C, ε, occ, 2),
        ))
        err = try
            f()
            nothing
        catch e
            e
        end
        if err isa Union{ArgumentError, DimensionMismatch}
            startswith(err.msg, "gradients: ") || push!(bad_prefix, idx)
        else
            push!(bad_type, idx)
        end
    end
    @test isempty(bad_type)
    @test isempty(bad_prefix)
    @test_throws "gradients: the atom count must be ≥ 0, got -1" GradientResult{Float64}(-1)
    @test_throws "gradients: every component must be a Float64 matrix of the size of the total, 3 × 2" GradientResult{Float64, typeof(nt)}(zeros(3, 2), nt)
    @test_throws "gradients: the total gradient must have 3 rows, got 2" GradientResult{Float64, typeof(nt)}(zeros(2, 2), nt)
    @test_throws "gradients: ε and occ must have the column axis of C, 3 orbitals" energy_weighted_density!(zeros(4, 4), zeros(4, 6), C, randn(2), occ, 2)
    @test_throws "gradients: W must be 4 × 4, got 3 × 4" energy_weighted_density!(zeros(3, 4), zeros(4, 6), C, ε, occ, 2)
    @test_throws "gradients: X must be 4 × at least 2 for 1 occupied orbitals, got 4 × 1" energy_weighted_density!(zeros(4, 4), zeros(4, 1), C, ε, occ, 2)
end

@testitem "gradients: result and W hold the StrictMode policy" tags = [:checks] setup = [WeightedCheck] begin
    using QuantumEngine.Gradients: GradientResult, energy_weighted_density!
    using StrictModeTest: test_signatures, @test_noalloc
    for T in (Float64, Float32)
        C, ε, occ = map(x -> T.(x), WeightedCheck.orbitals(8, WeightedCheck.CLOSED, 15))
        W, X = zeros(T, 8, 8), zeros(T, 8, 14)
        @test (@test_noalloc energy_weighted_density!(W, X, C, ε, occ, 10)) === W
        V = SubArray{T, 2, Matrix{T}, Tuple{UnitRange{Int}, UnitRange{Int}}, false}
        sigs = Any[
            (energy_weighted_density!, (Matrix{T}, Matrix{T}, Matrix{T}, Vector{T}, Vector{T}, Int)),
            (energy_weighted_density!, (V, Matrix{T}, V, Vector{T}, Vector{T}, Int)),
        ]
        @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)))
        @test all(f -> f.status === :pass, test_signatures(Any[(GradientResult{T}, (Int,))]; guarantees = (:typestable, :noboxing)))
    end
end
