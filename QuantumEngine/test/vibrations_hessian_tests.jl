# The Hessian of generic evaluators by forward-mode automatic differentiation, against closed forms,
# an analytic model and the finite-difference oracle.

@testitem "hessian: point-charge pair" setup = [VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: PointCharges
    r = 2.0
    pair = Molecule([Atom("H", [0.0, 0, 0]), Atom("H", [0.0, 0, r])])
    hr = hessian(PointCharges{Float64}([1.0, 1.0]), pair)
    H = hr.hessian
    @test H[3, 3] ≈ 2 / r^3 atol = 1.0e-10
    @test H[1, 1] ≈ -1 / r^3 atol = 1.0e-10
    @test H[2, 2] ≈ -1 / r^3 atol = 1.0e-10
    @test H[6, 3] ≈ -2 / r^3 atol = 1.0e-10
    @test H[4, 1] ≈ 1 / r^3 atol = 1.0e-10
    @test hr.energy ≈ 1 / r rtol = 4eps()
    @test hr.gradient[3, 1] ≈ 1 / r^2 rtol = 4eps()
    @test hr.route === :generic_ad && iszero(hr.iterations) && size(hr.apt) == (0, 0)
end

@testitem "hessian: ad equals analytic" setup = [VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian, AD_CHUNK
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: Harmonic3N, positions
    using LinearAlgebra: opnorm
    using Random: Xoshiro
    for (T, natom) in ((Float64, 3), (Float32, 3), (Float64, 4), (Float64, 12))
        rng = Xoshiro(8)
        mol = Molecule([Atom("C", T[cos(a), sin(a), a / 4]) for a in 1:natom])
        n = 3natom
        A = randn(rng, T, n, n)
        K = (A + A') / 2
        hr = hessian(Harmonic3N{T}(K, positions(T, mol) .+ T(0.1)), mol)
        @test hr.hessian isa AbstractMatrix{T}
        @test maximum(abs, hr.hessian - K) <= 4eps(T) * opnorm(K)
    end
    # 12 coordinates: a full chunk and a padded one; 36: several full chunks.
    @test cld(12, AD_CHUNK) > 1 && !iszero(rem(12, AD_CHUNK)) && cld(36, AD_CHUNK) > 2
end

@testitem "hessian: ad vs fd oracle" setup = [VibrationsModels, FDHessian] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: MorsePairsAD
    using .FDHessian: fd_hessian, fd_reference
    using LinearAlgebra: norm
    mol = Molecule([Atom("H", [0.0, 0.0, 0.0]), Atom("H", [1.5, 0.2, 0.0]), Atom("H", [0.4, 1.7, 0.3])])
    De, a, re = 0.17, 1.1, 1.8
    model = MorsePairsAD{Float64}(De, a, re)
    h = 1.0e-3
    D = [fd_hessian(model, mol; h = s * h)[1] for s in (1, 2, 4)]
    # δ: a gradient component sums 2 pair terms `g d_k`, each about 12 rounded operations (the
    # distance, the exponential, `g` and the product) on numbers no larger than the largest pair
    # force `2 De a |1 − ex| ex`; 2 × 12 eps of that force bounds the rounding.
    X = [mol.atoms[c].position for c in 1:3]
    F = maximum(2De * a * abs(1 - exp(-a * (norm(X[i] - X[j]) - re))) * exp(-a * (norm(X[i] - X[j]) - re)) for j in 1:3 for i in 1:(j - 1))
    R, bound = fd_reference(D..., 24eps() * F, h)
    @test all(abs.(hessian(model, mol).hessian .- R) .<= bound)
end

@testitem "hessian: apt" setup = [Fixtures, VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian
    using .VibrationsModels: PointCharges
    water = Fixtures.water()
    q = [0.8, -0.4, -0.4]
    hr = hessian(PointCharges{Float64}(q; dipole = true), water)
    @test size(hr.apt) == (3, 9)
    for a in 1:3, k in 1:3
        @test hr.apt[:, 3(a - 1) + k] ≈ q[a] * [k == 1, k == 2, k == 3] atol = 4eps()
    end
    @test size(hessian(PointCharges{Float64}(q), water).apt) == (0, 0)
end

@testitem "hessian: generic" setup = [Fixtures, VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.System: Molecule, PointCharge
    using StaticArrays: SVector
    using .VibrationsModels: MorsePairsAD
    using OffsetArrays: OffsetVector
    water = Fixtures.water()
    model = MorsePairsAD{Float64}(0.17, 1.1, 1.8)
    hr = hessian(model, water)
    @test all(isapprox.(hessian(model, Molecule(OffsetVector(water.atoms, -1))).hessian, hr.hessian; rtol = 8eps()))
    @test all(isapprox.(hessian(model, Molecule(view(water.atoms, :))).hessian, hr.hessian; rtol = 8eps()))
    # Point charges of the environment are seeded as constants; this model does not read them.
    charged = Molecule(water.atoms; point_charges = [PointCharge(0.5, SVector(3.0, 0.0, 0.0))])
    @test all(isapprox.(hessian(model, charged).hessian, hr.hessian; rtol = 8eps()))
end

@testitem "hessian: errors" setup = [VibrationsModels] begin
    using StaticArrays: SVector
    using QuantumEngine.Vibrations: hessian, _check_scf_hessian
    using QuantumEngine.SCF: HartreeFock, PackedJK, WithField
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: MorsePairsAD
    ghost = Molecule([Atom("H", [0.0, 0, 0]), Atom("BqH", [0.0, 0, 1.4])])
    calls = Ref(0)
    counting(mol) = (calls[] += 1; MorsePairsAD{Float64}(0.17, 1.1, 1.8)(mol))
    @test_throws "vibrations: atom 2 is a ghost; the Hessian has no ghost atoms" hessian(counting, ghost)
    @test iszero(calls[])
    # An evaluator whose gradient is not a gradient (its Jacobian is not symmetric).
    pair = Molecule([Atom("H", [0.0, 0, 0]), Atom("H", [0.0, 0, 1.4])])
    skew(mol) = (zero(mol.atoms[1].position[1]), [mol.atoms[2].position[1] 0 0; 0 0 0; 0 0 0][:, 1:2])
    @test_throws "vibrations: the Hessian of the evaluator is not symmetric" hessian(skew, pair)
    # An evaluator whose gradient has the wrong number of entries.
    short(mol) = (mol.atoms[1].position[1], reshape(collect(mol.atoms[1].position), 3, 1))
    @test_throws "vibrations: the evaluator returned 3 entries where 6 are needed" hessian(short, pair)
    # An evaluator that takes Float64 positions only raises its own MethodError.
    float_only(mol::Molecule{Float64}) = MorsePairsAD{Float64}(0.17, 1.1, 1.8)(mol)
    @test_throws MethodError hessian(float_only, pair)
    # A method of the self-consistent field whose Hessian is not built.
    @test_throws "vibrations: the SCF Hessian of this method is not built" _check_scf_hessian(WithField(HartreeFock(PackedJK()), SVector(0.0, 0.0, 1.0e-3)))
end

@testitem "hessian: signatures" tags = [:checks] setup = [VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: MorsePairsAD, PointCharges, Harmonic3N
    using StrictModeTest: test_signatures
    mol(T) = typeof(Molecule([Atom("H", T[0, 0, 0])]))
    sigs = Any[
        (hessian, (MorsePairsAD{Float64}, mol(Float64))),
        (hessian, (PointCharges{Float64, true}, mol(Float64))),
        (hessian, (Harmonic3N{Float32}, mol(Float32))),
    ]
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "hessian kernels: allocation-free" tags = [:checks] begin
    using QuantumEngine.Vibrations: _values!, _columns!
    using PureTaylor: Taylor
    using StrictModeTest: @test_noalloc
    S = Taylor{2, 1, 3, Float64, 3}
    G = [S((1.0, 2.0, 3.0)) S((4.0, 5.0, 6.0))]
    out = zeros(1, 2)
    @test all(isapprox.((@test_noalloc _values!(out, G)), [1.0 4.0]; rtol = 8eps()))
    H = zeros(2, 3)
    @test all(isapprox.((@test_noalloc _columns!(H, G, 2)), [0.0 2.0 3.0; 0.0 5.0 6.0]; rtol = 8eps()))
end
