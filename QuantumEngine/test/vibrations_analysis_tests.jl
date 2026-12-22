# The harmonic analysis: known internal spectra, the projection of rigid motions, linear and
# near-linear molecules, imaginary modes, mode signs, one atom and ghosts, the reduced mass of a
# diatomic, Float32 and generic inputs.

@testmodule AnalysisCheck begin
    using QuantumEngine.Vibrations: masses, principal_moments, _islinear, _rigid_motions
    using LinearAlgebra: qr, Diagonal

    """
        hessian(mol, λ; tr = nothing) -> (H, Q, D)

    A Cartesian Hessian of `mol` whose mass-weighted form is `Q Diagonal(λ) Qᵀ`, `Q` an orthonormal
    basis of the complement of the rigid motions `D` (`λ` must have its dimension), plus `D tr Dᵀ`
    when `tr` is given.
    """
    function hessian(mol, λ::Vector{T}; tr = nothing) where {T}
        m = masses(mol)
        linear = _islinear(principal_moments(mol, m), sqrt(eps(T)))
        D = _rigid_motions(mol, m, linear)
        n = size(D, 1)
        # A full-rank Cauchy matrix.
        A = T[1 / (i + 2j + 0.5) for i in 1:n, j in eachindex(λ)]
        A .-= D * (D' * A)
        Q = Matrix(qr(A).Q)[:, eachindex(λ)]
        K = Q * Diagonal(λ) * Q'
        isnothing(tr) || (K .+= D * tr * D')
        s = repeat(sqrt.(m); inner = 3)
        return Diagonal(s) * K * Diagonal(s), Q, D
    end
end

@testitem "analyze: harmonic model" setup = [Fixtures, AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze, FREQ_CM1
    using QuantumEngine.System: Atom, Molecule
    for T in (Float64, Float32)
        water = Fixtures.water()
        mol = Molecule([Atom(a.symbol, T.(a.position)) for a in water.atoms])
        λ = T[0.05, 0.3, 0.31]
        H, _, _ = AnalysisCheck.hessian(mol, λ)
        va = analyze(H, mol)
        @test va.frequencies_cm isa Vector{T}
        @test va.frequencies_cm ≈ sqrt.(λ) .* T(FREQ_CM1) rtol = 8eps(T)
        @test length(va.tr_eigenvalues) == 6 && !va.linear
        @test size(va.modes) == (9, 3)
        @test va.modes' * va.modes ≈ [1 0 0; 0 1 0; 0 0 1] atol = 64eps(T)
    end
end

@testitem "analyze: projection removes rigid motions" setup = [Fixtures, AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze, masses, _rigid_motions
    using LinearAlgebra: norm, opnorm, cross
    water = Fixtures.water()
    λ = [0.05, 0.3, 0.31]
    H, _, D = AnalysisCheck.hessian(water, λ)
    tr = [cos(i * j) for i in 1:6, j in 1:6]
    Htr, _, _ = AnalysisCheck.hessian(water, λ; tr = (tr + tr') / 2)
    va, vtr = analyze(H, water), analyze(Htr, water)
    @test vtr.frequencies_cm ≈ va.frequencies_cm rtol = 64eps()
    @test opnorm(D - D * (D' * D)) <= 4eps()
    # Benzene, a symmetric top: its two equal moments leave the axes in their plane free, and the
    # rotations about any orthonormal pair of them are still orthonormal.
    bz = Fixtures.benzene()
    mb = masses(bz)
    Db = _rigid_motions(bz, mb, false)
    @test opnorm(Db' * Db - [i == j for i in 1:6, j in 1:6]) <= 16eps()
    # D spans the rigid motions built here from their definition: √m_a e_k and √m_a (e_k × r_a), r_a
    # from the center of mass.
    m = masses(water)
    c = sum(m[a] * water.atoms[a].position for a in 1:3) / sum(m)
    e = ([1.0, 0, 0], [0.0, 1, 0], [0.0, 0, 1])
    R = zeros(9, 6)
    for a in 1:3, k in 1:3
        R[3(a - 1) .+ (1:3), k] = sqrt(m[a]) * e[k]
        R[3(a - 1) .+ (1:3), 3 + k] = sqrt(m[a]) * cross(e[k], water.atoms[a].position - c)
    end
    @test opnorm(R - D * (D' * R)) <= 64eps() * opnorm(R)
    @test opnorm(Matrix(vtr.projected_hessian) * D) <= 16eps() * opnorm(Matrix(vtr.projected_hessian))
    @test norm(D' * vtr.modes) <= 64eps()
end

@testitem "analyze: linear" setup = [AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze
    using QuantumEngine.System: Atom, Molecule
    r = 1.16 * 1.8897261246257702
    co2(angle) = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, r]), Atom("O", [r * sind(angle), 0.0, r * cosd(angle)])])
    lin = co2(180)
    H, _, _ = AnalysisCheck.hessian(lin, [0.02, 0.02, 0.5, 1.2])
    va = analyze(H, lin)
    @test va.linear && length(va.frequencies_cm) == 4 && length(va.tr_eigenvalues) == 5
    @test all(isfinite, va.frequencies_cm) && all(>(0), va.frequencies_cm)
    bent = co2(179)
    Hb, _, _ = AnalysisCheck.hessian(bent, [0.02, 0.5, 1.2])
    vb = analyze(Hb, bent)
    @test !vb.linear && length(vb.frequencies_cm) == 3 && length(vb.tr_eigenvalues) == 6
    @test all(isfinite, vb.frequencies_cm)
    # The degenerate bend: the same frequencies and modes, to the bit, on every run, each mode signed
    # by its largest component.
    again = analyze(H, lin)
    @test all(isapprox.(again.frequencies_cm, va.frequencies_cm; rtol = 8eps())) && all(isapprox.(again.modes, va.modes; rtol = 8eps()))
    @test va.frequencies_cm[1] ≈ va.frequencies_cm[2] rtol = 64eps()
    for q in eachcol(va.modes[:, 1:2])
        @test q[argmax(abs.(q))] > 0
    end
end

@testitem "analyze: imaginary" setup = [Fixtures, AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze, FREQ_CM1
    water = Fixtures.water()
    H, _, _ = AnalysisCheck.hessian(water, [-0.04, 0.3, 0.31])
    va = analyze(H, water)
    @test va.frequencies_cm[1] ≈ -sqrt(0.04) * FREQ_CM1 rtol = 64eps()
    @test count(<(0), va.frequencies_cm) == 1
end

@testitem "analyze: mode signs" setup = [Fixtures, AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze, _sign_mode!
    water = Fixtures.water()
    H, _, _ = AnalysisCheck.hessian(water, [0.05, 0.3, 0.31])
    va = analyze(H, water)
    for q in eachcol(va.modes)
        @test q[argmax(abs.(q))] > 0
    end
    # On a tie of magnitudes, the first component decides.
    @test all(isapprox.(_sign_mode!([-1.0, 1.0, 0.5]), [1.0, -1.0, -0.5]; rtol = 8eps()))
    @test all(isapprox.(_sign_mode!([1.0, -1.0]), [1.0, -1.0]; rtol = 8eps()))
    # The eigensolver's sign does not reach the modes: −H has the same modes in reverse order.
    @test analyze(-H, water).modes[:, 3:-1:1] ≈ va.modes rtol = 64eps()
end

@testitem "analyze: one atom and ghosts" begin
    using QuantumEngine.Vibrations: analyze
    using QuantumEngine.System: Atom, Molecule
    h = Molecule([Atom("H", [0.0, 0.0, 0.0])]; multiplicity = 2)
    va = analyze(zeros(3, 3), h)
    @test isempty(va.frequencies_cm) && size(va.modes) == (3, 0) && length(va.tr_eigenvalues) == 3
    ghost = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("BqO", [0.0, 0.0, 1.0])])
    @test_throws "vibrations: atom 2 is a ghost and has no mass" analyze(zeros(6, 6), ghost)
    h2 = Molecule([Atom("H", [0.0, 0, 0]), Atom("H", [0.0, 0, 1.4])])
    @test_throws "vibrations: the Hessian is 3 × 3, 2 atoms need 6 × 6" analyze(zeros(3, 3), h2)
end

@testitem "analyze: reduced mass of a diatomic" begin
    using QuantumEngine.Vibrations: analyze, masses
    using QuantumEngine.System: Atom, Molecule
    co = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 2.13])])
    k = 1.2
    H = zeros(6, 6)
    H[3, 3] = H[6, 6] = k
    H[3, 6] = H[6, 3] = -k
    va = analyze(H, co)
    m1, m2 = masses(co)
    # The reduced mass 1 / Σ_j q_j² / m_j of the mass-weighted stretch q = (√(m2/M), −√(m1/M)) on z.
    @test only(va.reduced_masses) ≈ (m1 + m2) * m1 * m2 / (m1^2 + m2^2) rtol = 4eps()
    @test va.linear && length(va.frequencies_cm) == 1
end

@testitem "analyze: generic inputs" setup = [Fixtures, AnalysisCheck] begin
    using QuantumEngine.Vibrations: analyze, HessianResult
    using OffsetArrays: OffsetArray
    using LinearAlgebra: Symmetric
    water = Fixtures.water()
    H, _, _ = AnalysisCheck.hessian(water, [0.05, 0.3, 0.31])
    va = analyze(H, water)
    @test all(isapprox.(analyze(view(H, :, :), water).frequencies_cm, va.frequencies_cm; rtol = 8eps()))
    @test analyze(Symmetric(H), water).frequencies_cm ≈ va.frequencies_cm rtol = 64eps()
    hr = HessianResult(Symmetric(H), -76.0, zeros(3, 3), zeros(0, 0), 0.0, 0, :generic_ad)
    @test all(isapprox.(analyze(hr, water).frequencies_cm, analyze(Symmetric(H), water).frequencies_cm; rtol = 8eps()))
    @test analyze(H, water; project = false).frequencies_cm[end] ≈ va.frequencies_cm[end] rtol = 64eps()
    @test_throws ArgumentError analyze(OffsetArray(H, -1, -1), water)
end

@testitem "_mass_weight!: allocation-free" tags = [:checks] begin
    using QuantumEngine.Vibrations: _mass_weight!
    using StrictModeTest: @test_noalloc
    H, K, m = rand(9, 9), zeros(9, 9), [16.0, 1.0, 1.0]
    @test (@test_noalloc _mass_weight!(K, H, m)) === K
end

@testitem "_project!: allocation-free" tags = [:checks] begin
    using QuantumEngine.Vibrations: _project!
    using StrictModeTest: @test_noalloc
    using LinearAlgebra: qr
    K, D = rand(9, 9), Matrix(qr(rand(9, 6)).Q)[:, 1:6]
    ws = (W = zeros(9, 6), C = zeros(6, 6), V = zeros(9, 6))
    @test (@test_noalloc _project!(K, D, ws)) === K
end

# The StrictMode sweep reaches `analyze` through the workload; this item proves both forms and the
# kernels in Float64 and Float32.
@testitem "analyze: signatures" tags = [:checks] begin
    using QuantumEngine.Vibrations: analyze, HessianResult, _mass_weight!, _project!, _rigid_motions, _sign_mode!
    using QuantumEngine.System: Atom, Molecule
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        MOL = typeof(Molecule([Atom("H", T[0, 0, 0])]))
        M, V = Matrix{T}, Vector{T}
        push!(
            sigs,
            (analyze, (M, MOL)),
            (analyze, (HessianResult{T}, MOL)),
            (_mass_weight!, (M, M, V)),
            (_project!, (M, M, NamedTuple{(:W, :C, :V), Tuple{M, M, M}})),
            (_rigid_motions, (MOL, V, Bool)),
            (_sign_mode!, (SubArray{T, 1, M, Tuple{Base.Slice{Base.OneTo{Int}}, Int}, true},)),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "_sign_mode!: allocation-free" tags = [:checks] begin
    using QuantumEngine.Vibrations: _sign_mode!
    using StrictModeTest: @test_noalloc
    Q = [-1.0 0.5; 0.2 -0.9]
    @test all(isapprox.((@test_noalloc _sign_mode!(view(Q, :, 1))), [1.0, -0.2]; rtol = 8eps()))
end
