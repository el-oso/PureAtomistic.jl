# Infrared intensities from the atomic polar tensor: the unit constant, a diatomic by hand, the sum
# over a complete set of modes, a rotated degenerate pair, the errors, and Float32.

@testmodule IRCheck begin
    using QuantumEngine.Vibrations: VibrationalAnalysis
    using LinearAlgebra: Symmetric

    """A `VibrationalAnalysis{T}` holding only the `modes` (columns) and atomic `masses` that `ir_intensities` reads."""
    function analysis(modes::AbstractMatrix{T}, masses::AbstractVector{T}) where {T}
        n = size(modes, 1)
        nm = size(modes, 2)
        return VibrationalAnalysis{T}(zeros(T, nm), Matrix(modes), ones(T, nm), Vector(masses), false, T[], Symmetric(zeros(T, n, n)))
    end

    """The polar tensor `q_a I₃` of point charges `q`: `∂μ_k/∂X_{a,c} = q_a δ_kc`."""
    charge_apt(q::AbstractVector{T}) where {T} = reduce(hcat, (q[a] * Matrix{T}([1 0 0; 0 1 0; 0 0 1]) for a in eachindex(q)))
end

@testitem "ir: constant" begin
    using QuantumEngine.Vibrations: IR_KM_PER_MOL
    # The oracle's 974.8801 (spectroscopy/ir.rs:71-72) and the CODATA 2018 value agree to 1e-5.
    println("IR_KM_PER_MOL = ", IR_KM_PER_MOL, ", oracle 974.8801, relative difference ", IR_KM_PER_MOL / 974.8801 - 1)
    @test IR_KM_PER_MOL ≈ 974.8801 rtol = 1.0e-5
end

@testitem "ir: point charges by hand" setup = [IRCheck] begin
    using QuantumEngine.Vibrations: ir_intensities, IR_KM_PER_MOL
    for T in (Float64, Float32)
        m1, m2, q = T(12), T(15.999), T(0.4)
        M = m1 + m2
        # The stretch of a diatomic on z, a mass-weighted unit vector.
        mode = T[0, 0, -sqrt(m2 / M), 0, 0, sqrt(m1 / M)]
        I = ir_intensities(IRCheck.charge_apt(T[q, -q]), IRCheck.analysis(reshape(mode, 6, 1), T[m1, m2]))
        μ = m1 * m2 / M
        @test I isa Vector{T}
        @test only(I) ≈ T(IR_KM_PER_MOL) * q^2 / μ rtol = 8eps(T)
    end
end

@testitem "ir: acoustic sum rule" setup = [IRCheck, Fixtures, VibrationsModels] begin
    using QuantumEngine.Vibrations: ir_intensities, IR_KM_PER_MOL, hessian
    using .VibrationsModels: PointCharges
    using LinearAlgebra: qr, norm
    q = [0.8, -0.3, -0.2]
    apt = hessian(PointCharges{Float64}(q; dipole = true), Fixtures.water()).apt
    # The atomic blocks sum to the total charge times the identity.
    @test sum(apt[:, 3(a - 1) .+ (1:3)] for a in 1:3) ≈ sum(q) * [1 0 0; 0 1 0; 0 0 1] rtol = 4eps()
    m = [15.999, 1.008, 1.008]
    # Any complete orthonormal set of 3N modes: the intensities sum to c Σ_a ‖P_a‖²_F / m_a.
    Q = Matrix(qr([cos(3i + 5j) for i in 1:9, j in 1:9]).Q)
    I = ir_intensities(apt, IRCheck.analysis(Q, m))
    @test sum(I) ≈ IR_KM_PER_MOL * sum(norm(apt[:, 3(a - 1) .+ (1:3)])^2 / m[a] for a in 1:3) rtol = 64eps()
end

@testitem "ir: degenerate pair invariant" setup = [IRCheck] begin
    using QuantumEngine.Vibrations: ir_intensities
    using LinearAlgebra: qr
    apt = [cos(i + 2j) for i in 1:3, j in 1:9]
    m = [12.0, 1.008, 1.008]
    Q = Matrix(qr([sin(2i + j) for i in 1:9, j in 1:9]).Q)
    pair = Q[:, 4:5]
    # Any rotation of a degenerate pair within its plane keeps the pair's total intensity.
    θ = 0.7
    rotated = pair * [cos(θ) -sin(θ); sin(θ) cos(θ)]
    I = ir_intensities(apt, IRCheck.analysis(pair, m))
    Ir = ir_intensities(apt, IRCheck.analysis(rotated, m))
    @test sum(Ir) ≈ sum(I) rtol = 16eps()
    @test !(Ir ≈ I)
end

@testitem "ir: errors" setup = [IRCheck] begin
    using QuantumEngine.Vibrations: ir_intensities, HessianResult
    using LinearAlgebra: Symmetric
    va = IRCheck.analysis(reshape([0.0, 0, -0.6, 0, 0, 0.8], 6, 1), [12.0, 16.0])
    hr = HessianResult{Float64}(Symmetric(zeros(6, 6)), -1.0, zeros(3, 2), zeros(0, 0), 0.0, 0, :generic_ad)
    @test_throws "vibrations: the Hessian result has no polar tensor; its evaluator returns no dipole" ir_intensities(hr, va)
    @test_throws "vibrations: the polar tensor is 3 × 3, the analysis needs 3 × 6" ir_intensities(zeros(3, 3), va)
    hr2 = HessianResult{Float64}(Symmetric(zeros(6, 6)), -1.0, zeros(3, 2), IRCheck.charge_apt([0.5, -0.5]), 0.0, 0, :generic_ad)
    @test all(isapprox.(ir_intensities(hr2, va), ir_intensities(hr2.apt, va); rtol = 8eps()))
end

# The StrictMode sweep reaches `ir_intensities` through the workload; this item proves both forms and
# the per-mode term in Float64 and Float32.
@testitem "ir_intensities: signatures" tags = [:checks] begin
    using QuantumEngine.Vibrations: VibrationalAnalysis, HessianResult, ir_intensities, _mode_intensity
    using StrictModeTest: test_signatures
    sigs = Any[]
    for T in (Float64, Float32)
        push!(
            sigs,
            (ir_intensities, (Matrix{T}, VibrationalAnalysis{T})),
            (ir_intensities, (HessianResult{T}, VibrationalAnalysis{T})),
            (_mode_intensity, (Matrix{T}, VibrationalAnalysis{T}, Int)),
        )
    end
    @test all(f -> f.status === :pass, test_signatures(sigs; guarantees = (:typestable, :noboxing)))
end

@testitem "ir: hessian to intensities" setup = [VibrationsModels] begin
    using QuantumEngine.Vibrations: hessian, analyze, ir_intensities, IR_KM_PER_MOL
    using QuantumEngine.System: Atom, Molecule
    using .VibrationsModels: PointCharges
    # Two opposite charges on z: one stretch, whose intensity is c q² (1/m₁ + 1/m₂).
    q = 0.4
    mol = Molecule([Atom("C", [0.0, 0.0, 0.0]), Atom("O", [0.0, 0.0, 2.1])])
    hr = hessian(PointCharges{Float64}([q, -q]; dipole = true), mol)
    va = analyze(hr, mol)
    m1, m2 = va.masses
    @test only(ir_intensities(hr, va)) ≈ IR_KM_PER_MOL * q^2 * (1 / m1 + 1 / m2) rtol = 64eps()
end
