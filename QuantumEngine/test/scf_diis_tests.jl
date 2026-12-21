# DIIS of `SCF`: the extrapolation against an independent solve of the same KKT system, the
# oracle's pruning, rejection and regularization rules, the LU solve, the subspace cap, extreme
# scales, generic indexing, errors and allocation.

@testmodule DIISRef begin
    using LinearAlgebra: dot, I, cond

    export kkt_reference, single_entry

    """
    The DIIS extrapolation of the pairs `(Fs[i], es[i])`, oldest first, from an independent solve
    of `[B −1; −1ᵀ 0][c; λ] = [0; −1]` with `B_ij = ⟨e_i, e_j⟩_F` and the diagonal regularized by
    `max(1e-7, 8 eps(T)) · max(|B_11|, 1e-12)`, solved with `\\` in Float64. Returns the
    extrapolated matrix, the coefficients and the condition number of the KKT matrix.
    """
    function kkt_reference(Fs, es)
        m = length(es)
        T = eltype(first(es))
        B = [dot(Float64.(es[i]), Float64.(es[j])) for i in 1:m, j in 1:m]
        r = max(1.0e-7, 8 * Float64(eps(T))) * max(abs(B[1, 1]), 1.0e-12)
        K = [B + r * I -ones(m); -ones(1, m) 0.0]
        c = (K \ [zeros(m); -1.0])[1:m]
        return sum(c[i] .* Float64.(Fs[i]) for i in 1:m), c, cond(K)
    end

    """An `n×n` matrix of type `T` that is zero except for `x` at `(i, j)`."""
    function single_entry(::Type{T}, n, x, i = 1, j = 2) where {T}
        e = zeros(T, n, n)
        e[i, j] = x
        return e
    end
end

# The errors are affine in x, e_i = A x_i − b with b = A x⋆ and x⋆ = Σ w_i x_i (Σ w_i = 1), so
# Σ c_i e_i = 0 at c = w, which the regularized solve returns up to the regularization. Class (b):
# the extrapolation solves a KKT system of order m + 1 with partial-pivot LU and sums m matrices.
# The backward error of LU is a few (m + 1) eps, amplified by κ(K) in c; F carries
# Σ|c_i| max‖F_i‖ times that, plus m eps per entry from the sum: bound
# 16 (m + 1) eps κ(K) Σ|c_i| max|F_i|.
@testitem "diis: exact on a linear model" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    using Random: MersenneTwister
    rng = MersenneTwister(11)
    n = 4
    A = randn(rng, n * n, 3)
    xs = [randn(rng, 3) for _ in 1:4]
    w = [0.1, 0.2, 0.3, 0.4]
    b = A * sum(w .* xs)
    Fs = [reshape([x; zeros(n * n - 3)], n, n) .+ 0.25 for x in xs]
    es = [reshape(A * x - b, n, n) for x in xs]
    d = DIIS{Float64}(n, 6)
    for (F, e) in zip(Fs, es)
        push!(d, F, e)
    end
    @test length(d) == 4
    F = zeros(n, n)
    @test extrapolate!(F, d) === true
    Fref, c, κ = kkt_reference(Fs, es)
    m = length(Fs)
    bound = 16 * (m + 1) * eps() * κ * sum(abs, c) * maximum(maximum(abs, Fi) for Fi in Fs)
    println("diis: linear model κ(K) = $κ, Σ|c| = $(sum(abs, c)), max|ΔF| = $(maximum(abs, F - Fref)), bound = $bound")
    @test maximum(abs, F - Fref) <= bound
    # c = w up to the regularization's relative weight r = 1e-7 times κ(B) (Class (b) of the
    # reference solve: 8 · 1e-7 κ).
    @test maximum(abs, c - w) <= 8 * 1.0e-7 * κ
    # The extrapolated error is the least-squares point of the affine model: c minimizes
    # ‖Σ c_i e_i‖ with Σ c_i = 1, so no single stored error is smaller.
    @test sum(c[i] .* es[i] for i in 1:m) |> x -> sqrt(sum(abs2, x)) <= minimum(sqrt(sum(abs2, e)) for e in es)
end

@testitem "diis: fewer than 2" begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    d = DIIS{Float64}(3, 6)
    @test extrapolate!(fill(7.0, 3, 3), d) === false
    push!(d, ones(3, 3), fill(0.5, 3, 3))
    F = [1.0 2 3; 4 5 6; 7 8 9]
    F0 = copy(F)
    @test extrapolate!(F, d) === false
    @test F == F0
    @test length(d) == 1
end

# Norms 1, 1, 1, 1 and then x: the oracle takes min‖e‖ once after the push and drops the oldest
# while more than 3 pairs are stored and ‖e_oldest‖ > 20 min‖e‖.
@testitem "diis: pruning" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS
    n = 3
    function pushed(last)
        d = DIIS{Float64}(n, 6)
        for k in 1:4
            push!(d, fill(Float64(k), n, n), single_entry(Float64, n, 1.0, k % n + 1, 1))
        end
        push!(d, zeros(n, n), single_entry(Float64, n, last))
        return d
    end
    # 1 > 20 · 0.01: the while loop drops 5 → 4 → 3 and stops at 3 pairs.
    @test length(pushed(0.01)) == 3
    # 1 < 20 · 0.1 and 1 < 20 · 0.07 (= 1.4): nothing is dropped.
    @test length(pushed(0.1)) == 5
    @test length(pushed(0.07)) == 5
    # 1 > 20 · 0.04 (= 0.8).
    @test length(pushed(0.04)) == 3
    # Three pairs are never pruned, whatever their norms.
    d = DIIS{Float64}(n, 6)
    push!(d, zeros(n, n), single_entry(Float64, n, 1.0e6))
    push!(d, zeros(n, n), single_entry(Float64, n, 1.0e3))
    push!(d, zeros(n, n), single_entry(Float64, n, 1.0e-6))
    @test length(d) == 3
end

# e₁ = u and e₂ = 1.1 u + 0.01 w with u ⟂ w: c₂ = −0.1 / (0.1² + 0.01²) ≈ −9.9 and c₁ ≈ 10.9, so
# Σ|c| ≈ 20.8 > 4; the oldest pair is dropped and one pair cannot extrapolate.
@testitem "diis: Σ|c| > 4 rejection" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    n = 3
    d = DIIS{Float64}(n, 6)
    e1 = single_entry(Float64, n, 1.0, 1, 2)
    e2 = 1.1 .* e1 .+ single_entry(Float64, n, 0.01, 3, 1)
    push!(d, ones(n, n), e1)
    push!(d, -ones(n, n), e2)
    _, c, _ = kkt_reference([ones(n, n), -ones(n, n)], [e1, e2])
    println("diis: rejection Σ|c| = $(sum(abs, c))")
    @test 4 < sum(abs, c) < 40
    F = fill(3.0, n, n)
    @test extrapolate!(F, d) === false
    @test length(d) == 1
    @test F == fill(3.0, n, n)
end

# Equal errors make B exactly singular; the regularization adds r B₁₁ to its diagonal, so
# B + r B₁₁ I has c = (½, ½). Class (b): the LU's rounding in c is a few eps times κ(K) ≈ 1/r (the
# elimination cancels B₁₁ against B₁₁(1 + r)); F sums two matrices with entries ≤ 2: bound
# 8 eps(T) κ(K) · 2.
@testitem "diis: singular B" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    for T in (Float64, Float32)
        n = 3
        d = DIIS{T}(n, 6)
        e = T[0 1 -2; -1 0 1; 2 -1 0]
        F1 = T[1 0 0; 0 2 0; 0 0 1]
        F2 = T[0 1 0; 1 0 0; 0 0 2]
        push!(d, F1, e)
        push!(d, F2, copy(e))
        F = zeros(T, n, n)
        @test extrapolate!(F, d) === true
        _, _, κ = kkt_reference([F1, F2], [e, e])
        println("diis: singular B, $T: κ(K) = $κ, max|ΔF| = $(maximum(abs, F - (F1 + F2) / 2))")
        @test maximum(abs, F - (F1 + F2) / 2) <= 8 * eps(T) * κ * 2
        @test length(d) == 2
    end
end

@testitem "diis: subspace cap" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!, reset!
    d = DIIS{Float64}(7, 6)
    for k in 1:8
        push!(d, fill(Float64(k), 7, 7), single_entry(Float64, 7, 1.0, k % 7 + 1, (k + 3) % 7 + 1))
    end
    @test length(d) == 6
    # The newest six are kept: the errors of pushes 3…8 are orthogonal unit matrices, so c = 1/6
    # each and F is their mean, (3 + … + 8) / 6 = 5.5. Class (b): 6 terms, 8 · 7 eps · 8.
    F = zeros(7, 7)
    @test extrapolate!(F, d) === true
    @test maximum(abs, F .- 5.5) <= 8 * 7 * eps() * 8
    @test reset!(d, 4) === d
    @test length(d) == 4
    @test extrapolate!(F, d) === true
    @test maximum(abs, F .- 6.5) <= 8 * 5 * eps() * 8
    @test length(reset!(d, 9)) == 4
    @test length(reset!(d, 0)) == 0
    @test extrapolate!(F, d) === false
end

# Errors with entries near 2^±600 extrapolate as the same errors at scale 1: the stored errors are
# scaled by powers of two, so B in the units of the largest error is the same bits. Errors far
# below the regularization's floor (|B₁₁| < 1e-12) give c = 1/m and F the mean of the stored F.
@testitem "diis: extreme scales" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!
    using Random: MersenneTwister
    rng = MersenneTwister(5)
    n = 4
    Fs = [randn(rng, n, n) for _ in 1:4]
    es = [randn(rng, n, n) for _ in 1:4]
    function extrapolated(scale)
        d = DIIS{Float64}(n, 6)
        for (F, e) in zip(Fs, es)
            push!(d, F, e .* scale)
        end
        F = zeros(n, n)
        @test extrapolate!(F, d) === true
        return F
    end
    F1 = extrapolated(1.0)
    @test extrapolated(2.0^600) == F1
    # 2^-600: B ≈ 1e-361 against the floor term 1e-19, so c = 1/4 to working precision. Class (b):
    # four terms with |F| ≤ 4, 8 · 5 eps · 4.
    @test maximum(abs, extrapolated(2.0^-600) - sum(Fs) / 4) <= 8 * 5 * eps() * 4
    # Subnormal errors.
    @test maximum(abs, extrapolated(floatmin(Float64) / 2^20) - sum(Fs) / 4) <= 8 * 5 * eps() * 4
    @test maximum(maximum(abs, e) for e in es) < 8
    @test extrapolated(2.0^1000) == F1
    # The range the docstring excludes: the largest scale is 2^997, so the floor term 1e-12 / s²
    # and the oldest B₁₁ (1e-400 in units of s²) underflow to zero, B is singular, the oldest pair is
    # dropped at the zero pivot, and the remaining two orthogonal errors give c = (1, 0).
    d = DIIS{Float64}(2, 6)
    push!(d, [1.0 0; 0 0], [1.0e-200 0; 0 0])
    push!(d, [2.0 0; 0 0], [1.0e-200 0; 0 0])
    push!(d, [3.0 0; 0 0], [0 0; 0 1.0e300])
    F = zeros(2, 2)
    @test extrapolate!(F, d) === true
    @test F == [2.0 0; 0 0]
    @test length(d) == 2
end

# An entry representable in the caller's type but not in T is refused like a non-finite one, and
# nothing is stored, so it cannot reach a later extrapolation.
@testitem "diis: input that overflows T" begin
    using QuantumEngine.SCF: DIIS, extrapolate!, reset!
    using QuantumEngine: NumericalError
    d = DIIS{Float32}(2, 4)
    @test_throws NumericalError push!(d, [1.0e300 0; 0 0], [1.0 0; 0 0])
    @test_throws "push! needs finite F and e" push!(d, [1.0 0; 0 0], [1.0e300 0; 0 0])
    @test length(d) == 0
    reset!(d, 0)
    push!(d, [1.0 0; 0 1], [1.0 0; 0 0])
    push!(d, [3.0 0; 0 3], [0 0; 1.0 0])
    Fx = zeros(Float32, 2, 2)
    @test extrapolate!(Fx, d) === true
    # Two orthogonal unit errors: c = (½, ½) up to the LU's rounding (κ(K) ≈ 3, class (b):
    # 8 eps(Float32) · 3 · 3).
    @test maximum(abs, Fx - Float32[2 0; 0 2]) <= 8 * eps(Float32) * 3 * 3
end

@testitem "diis: generic indexing" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!, reset!
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    rng = MersenneTwister(7)
    n = 5
    Fs = [randn(rng, n, n) for _ in 1:5]
    es = [randn(rng, n, n) for _ in 1:5]
    d = DIIS{Float64}(n, 6)
    foreach((F, e) -> push!(d, F, e), Fs, es)
    F = zeros(n, n)
    @test (@inferred extrapolate!(F, d)) === true
    @test (@inferred push!(d, Fs[1], es[1])) === d
    @test (@inferred reset!(d, 2)) === d
    @test (@inferred length(d)) === 2

    off(A) = OffsetArray(copy(A), -3, 2)
    function padded(A)
        B = fill(NaN, size(A) .+ 2)
        B[2:(end - 1), 2:(end - 1)] .= A
        return view(B, 2:(size(A, 1) + 1), 2:(size(A, 2) + 1))
    end
    for wrap in (off, padded)
        dw = DIIS{Float64}(n, 6)
        foreach((F, e) -> push!(dw, wrap(F), wrap(e)), Fs, es)
        Fw = wrap(zeros(n, n))
        @test extrapolate!(Fw, dw) === true
        @test collect(Fw) == F
        @test axes(Fw) == axes(wrap(F))
    end
    for T in (Float64, Float32)
        @test (@inferred extrapolate!(zeros(T, 2, 2), DIIS{T}(2, 3))) === false
    end
end

@testitem "diis: errors" begin
    using QuantumEngine.SCF: DIIS, extrapolate!, reset!
    using QuantumEngine: NumericalError
    @test_throws "scf: DIIS needs nao ≥ 0, got -1" DIIS{Float64}(-1, 6)
    @test_throws "scf: DIIS needs a subspace of at least 2 pairs, got 1" DIIS{Float64}(3, 1)
    d = DIIS{Float64}(3, 6)
    @test_throws "scf: push! needs F and e of size 3 × 3, got 3 × 3 and 2 × 3" push!(d, zeros(3, 3), zeros(2, 3))
    @test_throws "scf: push! needs F and e of size 3 × 3, got 3 × 4 and 3 × 3" push!(d, zeros(3, 4), zeros(3, 3))
    @test_throws "scf: extrapolate! needs F of size 3 × 3, got 2 × 2" extrapolate!(zeros(2, 2), d)
    @test_throws "scf: reset! needs keep ≥ 0, got -1" reset!(d, -1)
    @test_throws NumericalError push!(d, zeros(3, 3), fill(NaN, 3, 3))
    @test_throws "push! needs finite F and e" push!(d, fill(Inf, 3, 3), zeros(3, 3))
    @test length(d) == 0
    # The stored matrices are written by push! and extrapolate!: inputs that share their memory
    # are refused.
    push!(d, ones(3, 3), ones(3, 3))
    push!(d, zeros(3, 3), fill(2.0, 3, 3))
    stored = reshape(view(d.F, :, 1), 3, 3)
    @test_throws "scf: push! needs F and e that do not share memory with the stored pairs" push!(d, stored, zeros(3, 3))
    @test_throws "scf: push! needs F and e that do not share memory with the stored pairs" push!(d, zeros(3, 3), reshape(view(d.E, :, 2), 3, 3))
    @test_throws "scf: extrapolate! needs an F that does not share memory with the stored pairs" extrapolate!(stored, d)
    @test_throws "scf: extrapolate! needs an F that does not share memory with the stored pairs" extrapolate!(reshape(d.out, 3, 3), d)
    @test length(d) == 2
end

# Two channels share one set of coefficients, those of the errors of both channels taken together:
# the extrapolation equals the KKT solve on the stacked errors, applied to the stacked Fock
# matrices. Class (b), the bound of "diis: exact on a linear model".
@testitem "diis: channels extrapolated together" setup = [DIISRef] begin
    using QuantumEngine.SCF: DIIS, extrapolate!, reset!
    using Random: MersenneTwister
    rng = MersenneTwister(3)
    n = 4
    Fα, Fβ = [randn(rng, n, n) for _ in 1:4], [randn(rng, n, n) for _ in 1:4]
    eα, eβ = [randn(rng, n, n) for _ in 1:4], [randn(rng, n, n) for _ in 1:4]
    d = DIIS{Float64}(n, 6; channels = 2)
    for k in 1:4
        @test push!(d, (Fα[k], Fβ[k]), (eα[k], eβ[k])) === d
    end
    @test length(d) == 4
    F = (zeros(n, n), zeros(n, n))
    @test extrapolate!(F, d) === true
    Fref, c, κ = kkt_reference([vcat(Fα[k], Fβ[k]) for k in 1:4], [vcat(eα[k], eβ[k]) for k in 1:4])
    bound = 16 * 5 * eps() * κ * sum(abs, c) * maximum(maximum(abs, vcat(Fα[k], Fβ[k])) for k in 1:4)
    println("diis: two channels κ(K) = $κ, max|ΔF| = $(maximum(abs, vcat(F...) - Fref)), bound = $bound")
    @test maximum(abs, vcat(F...) - Fref) <= bound
    # Separate coefficients per channel are another extrapolation.
    @test maximum(abs, F[1] - kkt_reference(Fα, eα)[1]) > 1.0e3 * bound
    @test_throws "scf: push! needs 2 matrices per argument, got 1" push!(d, Fα[1], eα[1])
    @test_throws "scf: extrapolate! needs 2 matrices per argument, got 1" extrapolate!(zeros(n, n), d)
    @test_throws "scf: push! needs F and e of size 4 × 4, got 4 × 4 and 3 × 4" push!(d, (Fα[1], Fβ[1]), (eα[1], zeros(3, 4)))
    @test_throws "scf: DIIS needs at least 1 channel, got 0" DIIS{Float64}(n, 6; channels = 0)
    @test length(d) == 4
    @test length(reset!(d, 0)) == 0
    @test extrapolate!(F, d) === false
end

@testitem "diis: channels hold the StrictMode policy" tags = [:checks] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.SCF: DIIS, extrapolate!
    sigs = Any[]
    for T in (Float64, Float32)
        M = Matrix{T}
        push!(sigs, (push!, (DIIS{T}, Tuple{M, M}, Tuple{M, M})), (push!, (DIIS{T}, M, M)), (extrapolate!, (Tuple{M, M}, DIIS{T})), (extrapolate!, (M, DIIS{T})))
    end
    @test (test_signatures(sigs; guarantees = (:typestable, :noboxing, :noalloc)); true)
end

# The step of each reference on its state, and the channel count of its DIIS. JET on the three steps
# takes about a minute, so the item runs with the full suite, not per push.
@testitem "diis: scf steps hold the StrictMode policy" tags = [:checks] begin
    using StrictModeTest: test_signatures
    using QuantumEngine.SCF: SCFState, scf_step!, HartreeFock, DirectJK, RestrictedReference, UnrestrictedReference,
        RestrictedOpenReference, _diis_channels
    oh = Molecule([Atom("O", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.83])]; multiplicity = 2)
    h2 = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [0.0, 0.0, 1.4])])
    steps = Any[]
    for (ref, mol) in ((RestrictedReference(), h2), (UnrestrictedReference(), oh), (RestrictedOpenReference(), oh))
        st = SCFState(ref, mol, build_basis(mol, "sto-3g"), HartreeFock(DirectJK()))
        push!(steps, (scf_step!, (typeof(st),)), (_diis_channels, (typeof(ref),)))
        close(st)
    end
    @test (test_signatures(steps; guarantees = (:typestable, :noboxing)); true)
end
