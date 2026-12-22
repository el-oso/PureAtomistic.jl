# The result types, masses and principal moments of `Vibrations`, its error prefix, and the model
# evaluators and finite-difference oracle that the tests of the module share.

@testitem "vibrations: types" begin
    using QuantumEngine.Vibrations: HessianResult, VibrationalAnalysis, Thermochemistry
    using LinearAlgebra: Symmetric
    for T in (Float64, Float32)
        H = Symmetric(Matrix{T}([2 1; 1 3]))
        hr = HessianResult{T}(H, T(-1.5), zeros(T, 3, 1), zeros(T, 0, 0), T(1.0e-9), 4, :generic_ad)
        @test hr isa HessianResult{T}
        @test fieldtype(typeof(hr), :hessian) === Symmetric{T, Matrix{T}}
        @test isapprox(hr.energy, T(-1.5); rtol = 8eps(T)) && (hr.iterations, hr.route) == (4, :generic_ad)
        @test size(hr.apt) == (0, 0) && size(hr.gradient) == (3, 1)
        @test HessianResult(H, T(-1.5), zeros(T, 3, 1), zeros(T, 0, 0), T(0), 0, :generic_ad) isa HessianResult{T}

        va = VibrationalAnalysis{T}(T[1, 2], ones(T, 6, 2), T[1, 1], T[1, 2], false, zeros(T, 4), Symmetric(zeros(T, 6, 6)))
        @test va isa VibrationalAnalysis{T}
        @test !va.linear && all(isapprox.(va.frequencies_cm, T[1, 2]; rtol = 8eps(T))) && all(isapprox.(va.masses, T[1, 2]; rtol = 8eps(T)))
        @test fieldtype(typeof(va), :projected_hessian) === Symmetric{T, Matrix{T}}

        S = (trans = T(1), rot = T(2), vib = T(3), elec = T(4), total = T(10))
        th = Thermochemistry{T}(T(298.15), T(101325), T(0.02), T(-1), T(-0.99), T(-1.01), S)
        @test th isa Thermochemistry{T}
        @test isapprox(th.S.total, T(10); rtol = 8eps(T)) && isapprox(th.temperature, T(298.15); rtol = 8eps(T))
        @test fieldtype(typeof(th), :S) === NamedTuple{(:trans, :rot, :vib, :elec, :total), NTuple{5, T}}
        # A constructor converts its fields to T.
        @test Thermochemistry{T}(298, 101325, 0, 0, 0, 0, S).pressure === T(101325)
        # The outer constructors take T from the Hessian, the frequencies and the energies and convert
        # the rest, integers included.
        @test HessianResult(H, -1.5, zeros(3, 1), zeros(0, 0), 0, 0, :generic_ad).energy === T(-1.5)
        @test VibrationalAnalysis(T[1, 2], ones(6, 2), [1, 1], [1, 2], false, zeros(4), Symmetric(zeros(6, 6))).modes isa Matrix{T}
        @test Thermochemistry(298, 101325, T(0.02), T(-1), T(-0.99), T(-1.01), (trans = 1, rot = 2, vib = 3, elec = 4, total = 10)).S.total === T(10)
    end
end

# The StrictMode sweep judges no type constructor, so this item proves the constructors of the
# three result types.
@testitem "vibrations: constructors" tags = [:checks] begin
    using QuantumEngine.Vibrations: HessianResult, VibrationalAnalysis, Thermochemistry
    using LinearAlgebra: Symmetric
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        M, V, Sy = Matrix{T}, Vector{T}, Symmetric{T, Matrix{T}}
        push!(
            sigs,
            (HessianResult{T}, (Sy, T, M, M, T, Int, Symbol)),
            (VibrationalAnalysis{T}, (V, M, V, V, Bool, V, Sy)),
            (Thermochemistry{T}, (T, T, T, T, T, T, NamedTuple{(:trans, :rot, :vib, :elec, :total), NTuple{5, T}})),
            (HessianResult, (Sy, T, M, M, T, Int, Symbol)),
            (VibrationalAnalysis, (V, M, V, V, Bool, V, Sy)),
            (Thermochemistry, (T, T, T, T, T, T, NamedTuple{(:trans, :rot, :vib, :elec, :total), NTuple{5, T}})),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "masses: tables" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: masses
    using QuantumEngine.System: Atom, Molecule
    using QuantumEngine.Units: element
    using OffsetArrays: OffsetVector
    water = Fixtures.water()
    @test all(isapprox.(masses(water), [element(8).mass_most_abundant, element(1).mass_most_abundant, element(1).mass_most_abundant]; rtol = 8eps()))
    @test element(1).mass_most_abundant != 1.008
    # The standard atomic weights: the oracle's table for H, C, N and O.
    hcno = Molecule([Atom("H", [0.0, 0, 0]), Atom("C", [0.0, 0, 1]), Atom("N", [0.0, 0, 2]), Atom("O", [0.0, 0, 3])])
    @test all(isapprox.(masses(hcno; average = true), [1.008, 12.011, 14.007, 15.999]; rtol = 8eps()))
    # An atom's own mass is kept by default and ignored by `average`.
    heavy = Molecule([Atom("H", [0.0, 0, 0]; mass = 2.014), Atom("H", [0.0, 0, 1])])
    @test isapprox(masses(heavy)[1], 2.014; rtol = 8eps())
    @test all(isapprox.(masses(heavy; average = true), [1.008, 1.008]; rtol = 8eps()))
    # Float32 positions give Float32 masses.
    mol32 = Molecule([Atom("O", Float32[0, 0, 0]), Atom("H", Float32[0, 0, 1])])
    @test masses(mol32) isa Vector{Float32}
    @test all(isapprox.(masses(mol32; average = true), Float32[15.999, 1.008]; rtol = 8eps(Float32)))
    # An offset vector of atoms gives the same masses.
    atoms = collect(water.atoms)
    @test all(isapprox.(masses(Molecule(OffsetVector(atoms, -1))), masses(water); rtol = 8eps()))
    # A ghost atom has no mass.
    ghost = Molecule([Atom("H", [0.0, 0, 0]), Atom("BqO", [0.0, 0, 1])])
    @test_throws "vibrations: atom 2 is a ghost and has no mass" masses(ghost)
    @test_throws "vibrations: atom 2 is a ghost and has no mass" masses(ghost; average = true)
end

@testitem "principal moments" setup = [Fixtures] begin
    using QuantumEngine.Vibrations: masses, principal_moments, _islinear
    using QuantumEngine.System: Atom, Molecule
    using StaticArrays: SVector
    # Water in the yz plane with its C2 axis along z: the moments are Σ m z′², Σ m y² and their sum.
    water = Fixtures.water()
    m = masses(water)
    y = [a.position[2] for a in water.atoms]
    z = [a.position[3] for a in water.atoms]
    zc = sum(m .* z) / sum(m)
    Iyy = sum(m .* (z .- zc) .^ 2)
    Izz = sum(m .* y .^ 2)
    @test principal_moments(water, m) ≈ SVector(sort([Iyy, Izz, Iyy + Izz])...) rtol = 8eps()
    @test issorted(principal_moments(water, m))
    @test !_islinear(principal_moments(water, m), sqrt(eps()))
    # The moments depend on the masses given, not the atoms' own.
    @test principal_moments(water, 2 .* m) ≈ 2 .* principal_moments(water, m) rtol = 8eps()
    # CO2: linear at 180°, with two equal moments 2 m_O r²; bent at 179° and 170°.
    co2 = Fixtures.co2()
    mc = masses(co2)
    r = co2.atoms[2].position[1]
    I = principal_moments(co2, mc)
    @test I[1] <= 8eps() * I[3]
    @test I[2] ≈ 2 * mc[2] * r^2 rtol = 8eps()
    @test I[3] ≈ 2 * mc[2] * r^2 rtol = 8eps()
    @test _islinear(I, sqrt(eps()))
    for angle in (179.0, 170.0)
        bent = Fixtures.co2(angle)
        @test !_islinear(principal_moments(bent, masses(bent)), sqrt(eps()))
    end
    # A rotated linear molecule in Float32 is linear under the default tolerance.
    axis = [1.0, 2.0, 3.0] / sqrt(14.0)
    θ = 0.7
    K = [0 -axis[3] axis[2]; axis[3] 0 -axis[1]; -axis[2] axis[1] 0]
    R = Float32.([1 0 0; 0 1 0; 0 0 1] + sin(θ) * K + (1 - cos(θ)) * K * K)
    atoms32 = [Atom(a.symbol, R * Float32.(a.position)) for a in co2.atoms]
    mol32 = Molecule(atoms32)
    I32 = principal_moments(mol32, masses(mol32))
    @test I32 isa SVector{3, Float32}
    @test _islinear(I32, sqrt(eps(Float32)))
    @test !_islinear(principal_moments(Molecule([Atom(a.symbol, R * Float32.(a.position)) for a in water.atoms]), Float32.(m)), sqrt(eps(Float32)))
    # One atom has no rotation: not linear, all moments zero.
    atom = Molecule([Atom("H", [1.0, 2.0, 3.0])])
    @test iszero(principal_moments(atom, masses(atom)))
    @test !_islinear(principal_moments(atom, masses(atom)), sqrt(eps()))
    @test_throws "vibrations: 2 masses for 3 atoms" principal_moments(water, m[1:2])
end

@testitem "errors: vibrations prefix" setup = [Fixtures, Throws] begin
    using QuantumEngine.Vibrations: masses, principal_moments
    using QuantumEngine.System: Atom, Molecule
    ghost = Molecule([Atom("BqH", [0.0, 0, 0])])
    @test Throws.raises(ArgumentError, () -> masses(ghost))
    @test Throws.raises("vibrations: ", () -> masses(ghost))
    @test Throws.raises(DimensionMismatch, () -> principal_moments(Fixtures.water(), [1.0]))
    @test Throws.raises("vibrations: ", () -> principal_moments(Fixtures.water(), [1.0]))
end

@testitem "vibrations: models" setup = [VibrationsModels, FDHessian, Fixtures] begin
    using LinearAlgebra: I
    using .VibrationsModels: PointCharges, MorsePairsAD, Harmonic3N, positions
    using .FDHessian: with_positions
    using QuantumEngine.System: Atom, Molecule
    using PureTaylor: Taylor, value, derivatives
    using StaticArrays: SVector
    water = Fixtures.water()
    X0 = positions(Float64, water)
    h = 1.0e-6
    # The gradient projected on a fixed direction against the 3- and 5-point differences of the
    # energy: |G·d − g5| ≤ 2 (|g5 − g3| + noise), noise = √130 / 12h · σ for an energy error σ.
    d = reshape([0.3, -0.2, 0.5, 0.1, 0.4, -0.3, -0.25, 0.15, 0.2], 3, 3)
    K = let A = [sin(i * j + 1.0) for i in 1:9, j in 1:9]
        (A + A') / 2 + 9I
    end
    models = (
        PointCharges{Float64}([1.0, -0.5, -0.5]),
        PointCharges{Float64}([1.0, -0.5, -0.5]; dipole = true),
        MorsePairsAD{Float64}(0.17, 1.1, 1.8),
        Harmonic3N{Float64}(K, X0 .+ 0.05),
    )
    for model in models
        E(s) = first(model(with_positions(water, X0 .+ s .* d)))
        es = [E(j * h) for j in (-2, -1, 1, 2)]
        g3 = (es[3] - es[2]) / 2h
        g5 = (8 * (es[3] - es[2]) - (es[4] - es[1])) / 12h
        G = model(water)[2]
        σ = 4eps() * maximum(abs, es)
        noise = sqrt(130.0) / 12h * σ
        @test abs(sum(G .* d) - g5) <= 2 * (abs(g5 - g3) + noise)
    end
    # The dipole is Σ q_i R_i, and the energy of two unit charges is 1 / r.
    q = [1.0, -0.5, -0.5]
    E, G, μ = models[2](water)
    @test μ ≈ [sum(q .* X0[k, :]) for k in 1:3] rtol = 8eps()
    @test length(models[1](water)) == 2 && length(models[2](water)) == 3
    pair = Molecule([Atom("H", [0.0, 0, 0]), Atom("H", [0.0, 0, 2.0])])
    E2, G2 = PointCharges{Float64}([1.0, 1.0])(pair)
    @test E2 ≈ 0.5 rtol = 8eps()
    @test G2[3, 1] ≈ 0.25 rtol = 8eps()
    @test G2[3, 2] ≈ -0.25 rtol = 8eps()
    # Series of PureTaylor stand for the positions: the values are those of Float64, the first-order
    # parts of the energy are the gradient, and the first-order parts of the dipole are the charges.
    # Every coordinate has the full variable mask, so the positions share one concrete type.
    S = Taylor{9, 1, 2^9 - 1, Float64, 10}
    Xs = [S(ntuple(j -> j == 1 ? X0[k] : (j - 1 == k ? 1.0 : 0.0), Val(10))) for k in 1:9]
    mol_t = Molecule([Atom{S}(a.Z, a.symbol, SVector{3, S}(Xs[3a_i - 2], Xs[3a_i - 1], Xs[3a_i]), false, zero(S)) for (a_i, a) in enumerate(water.atoms)])
    ones9 = ntuple(_ -> 1.0, Val(9))
    for model in models
        Ef, Gf = model(water)[1:2]
        r = model(mol_t)
        @test value(r[1]) ≈ Ef rtol = 8eps()
        @test value.(r[2]) ≈ Gf rtol = 8eps()
        @test collect(derivatives(r[1], ones9)[2:end]) ≈ vec(Gf) rtol = 16eps() atol = 16eps()
    end
    μt = models[2](mol_t)[3]
    for k in 1:3
        dμ = derivatives(μt[k], ones9)
        @test dμ[1] ≈ μ[k] rtol = 8eps()
        @test all(isapprox.(collect(dμ[2:end]), vec([j == k ? q[a] : 0.0 for j in 1:3, a in 1:3]); rtol = 8eps()))
    end
    @test_throws "PointCharges: 2 charges for 3 atoms" PointCharges{Float64}([1.0, 1.0])(water)
    @test_throws "Harmonic3N: (3, 2) positions for the reference (3, 3)" Harmonic3N{Float64}(K, X0)(Molecule(water.atoms[1:2]))
end


@testitem "fd hessian: harmonic" setup = [VibrationsModels, FDHessian, Fixtures] begin
    using .VibrationsModels: PointCharges, Harmonic3N, positions
    using .FDHessian: fd_hessian, fd_reference
    using LinearAlgebra: I
    water = Fixtures.water()
    X0 = positions(Float64, water)
    K = let A = [cos(i + 2j) for i in 1:9, j in 1:9]
        (A + A') / 2 + 5I
    end
    model = Harmonic3N{Float64}(K, X0 .+ 0.02)
    # The gradient is linear, so every difference and the truncation term vanish; the noise is the
    # rounding of K δ.
    δG = 16eps() * maximum(abs, K) * 9 * maximum(abs, X0 .+ 0.02)
    H1, apt = fd_hessian(model, water; h = 1.0e-3)
    H2, _ = fd_hessian(model, water; h = 2.0e-3)
    H4, _ = fd_hessian(model, water; h = 4.0e-3)
    @test size(apt) == (0, 0)
    R, b = fd_reference(H1, H2, H4, δG, 1.0e-3)
    @test all(abs.(R .- K) .<= b)
    # The polar tensor of point charges is q_a e_k, exactly linear in the positions.
    q = [1.0, -0.5, -0.5]
    ev = PointCharges{Float64}(q; dipole = true)
    Hq, P = fd_hessian(ev, water; h = 1.0e-3)
    @test size(P) == (3, 9)
    @test P ≈ reshape([k == kp ? q[a] : 0.0 for k in 1:3, kp in 1:3, a in 1:3], 3, 9) rtol = 1.0e-9 atol = 1.0e-9
    # fd_reference on D_s = 1 + s² + s⁴ at h = 0.1: R = 1 − 4h⁴, its remainder 4h⁴ = |R_h − R_2h| / 15,
    # and the rounding term 3δ/(2h).
    R1, b1 = fd_reference([1.0101], [1.0416], [1.1856], 0.3, 0.1)
    @test R1 ≈ [0.9996] && b1 ≈ [4.0e-4 + 4.5]
    @test_throws "fd_reference: the rounding δ must be positive, got 0.0" fd_reference([1.0101], [1.0416], [1.1856], 0.0, 0.1)
end
