# The types of `Response` and the natural transition orbitals, on amplitudes made by hand over converged
# orbitals.

@testmodule NTORef begin
    using QuantumEngine
    using QuantumEngine.SCF: SCF, RestrictedReference, UnrestrictedReference, HartreeFock, PackedJK, SCFOptions, SCFResult
    using QuantumEngine.Response: Excitation
    using StaticArrays: SVector

    export scf_of, state, with_orbitals

    "The converged Hartree–Fock result of `mol` in STO-3G, and the basis."
    function scf_of(ref, mol)
        bs = build_basis(mol, "sto-3g")
        return SCF.run_scf(ref, mol, bs, HartreeFock(PackedJK()); options = SCFOptions(; energy_tol = 1.0e-10)), bs
    end

    "A state with the amplitudes `X` (and `Y`) and no transition properties."
    state(X, Y = nothing; spin = length(X) == 1 ? :singlet : :unrestricted, energy = 0.5) =
        Excitation{Float64, length(X)}(energy, X, Y, 0.0, 0.0, zero(SVector{3, Float64}), spin)

    "The result `r` with the orbitals `C`."
    with_orbitals(r::SCFResult, C) = SCFResult(
        r.reference, r.energy, r.iterations, r.density, r.fock, C, r.mo_energies, r.occupations, r.n_alpha, r.n_beta,
        r.energy_components, r.history,
    )
end

# Amplitudes of known decomposition, `X = V diag(s) Uᵀ` with plane rotations `V` (2 virtual orbitals) and `U`
# (among the occupied orbitals 1 and 4 of water).
@testitem "nto: svd" setup = [Fixtures, NTORef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Response: nto
    mol = Fixtures.water()
    r, bs = scf_of(RestrictedReference(), mol)
    C = r.mo_coefficients[1]
    Co, Cv = C[:, 1:5], C[:, 6:7]
    # Rank one: a hole and a particle in closed form.
    u, v = [0.6, 0.0, 0.0, 0.8, 0.0], [0.28, 0.96]
    one_pair = nto(state((v * u',)), r, bs, mol)
    @test one_pair.weights[1] ≈ [1.0, 0.0] atol = 1.0e-14
    @test one_pair.participation_ratio ≈ 1 atol = 1.0e-14
    @test one_pair.particles[1][:, 1] * one_pair.holes[1][:, 1]' ≈ (Cv * v) * (Co * u)' atol = 1.0e-13
    @test isempty(one_pair.deexcitation_weights[1])
    # Rank two with the weights 0.64 and 0.36.
    U = [0.6 0.8; 0 0; 0 0; 0.8 -0.6; 0 0]
    V = [0.28 0.96; 0.96 -0.28]
    X = V * [0.8 0; 0 0.6] * U'
    two = nto(state((X,), (X ./ 10,)), r, bs, mol)
    @test two.weights[1] ≈ [0.64, 0.36] atol = 1.0e-14
    @test two.deexcitation_weights[1] ≈ [0.0064, 0.0036] atol = 1.0e-15
    @test sum(two.weights[1]) ≈ 1 atol = 1.0e-14
    @test two.participation_ratio ≈ 1 / (0.64^2 + 0.36^2) atol = 1.0e-13
    @test two.participation_ratio >= 1
    for k in 1:2
        @test two.particles[1][:, k] * two.holes[1][:, k]' ≈ (Cv * V[:, k]) * (Co * U[:, k])' atol = 1.0e-13
    end
    # Water lies in the yz plane, so every centroid does.
    @test abs(two.hole_centroid[1]) <= 1.0e-12 && abs(two.particle_centroid[1]) <= 1.0e-12
    @test two.distance ≈ sqrt(sum(abs2, two.particle_centroid - two.hole_centroid))
end

# The pairs of each spin block are orthonormal, and each hole is orthogonal to each particle, as far as the
# converged orbitals are orthonormal.
@testitem "nto: orthonormal" setup = [Fixtures, NTORef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Response: nto
    using QuantumEngine.Integrals: overlap
    using LinearAlgebra: I
    X = [0.3 0.1 -0.2 0.5 0.4; -0.1 0.6 0.2 0.1 -0.3]
    X ./= sqrt(sum(abs2, X))
    mol = Fixtures.water()
    for (ref, amplitudes) in ((RestrictedReference(), (X,)), (UnrestrictedReference(), (0.6X, 0.8X)))
        r, bs = scf_of(ref, mol)
        S = overlap(bs)
        n = nto(state(amplitudes), r, bs, mol)
        @test sum(sum, n.weights) ≈ 1 atol = 1.0e-14
        for (H, P) in zip(n.holes, n.particles)
            @test H' * S * H ≈ I atol = 1.0e-9
            @test P' * S * P ≈ I atol = 1.0e-9
            @test maximum(abs, H' * S * P) <= 1.0e-9
        end
    end
end

# The sign of a pair follows its hole, so orbitals of the other sign give the same pairs; and the pair of
# H2/STO-3G has its overlap of the moduli in closed form. With the normalized s functions a and b of overlap
# S, `|ψ_g ψ_u| = |a² − b²| / (2 √(1 − S²))`, whose integral is that of the half spaces: over the primitives of
# one atom, `Σ_ij c_i c_j N_i N_j (π/p)^{3/2} erf(√p R/2) / √(1 − S²)`, p = α_i + α_j.
@testitem "nto: sign and order" setup = [Fixtures, NTORef] begin
    using QuantumEngine.SCF: RestrictedReference
    using QuantumEngine.Response: nto
    using QuantumEngine.DFT: build_grid, grid_level_spec
    using QuantumEngine.Integrals: Integrals, overlap
    using QuantumEngine.Basis: primitive_norm
    mol = Fixtures.h2()
    r, bs = scf_of(RestrictedReference(), mol)
    e = state((fill(-1.0, 1, 1),))
    a = nto(e, r, bs, mol)
    flipped = with_orbitals(r, (r.mo_coefficients[1] .* [-1.0 1.0],))
    b = nto(e, flipped, bs, mol)
    @test a.holes[1] == b.holes[1]
    @test a.holes[1][1, 1] > 0
    @test a.particles[1] == -b.particles[1]
    sh, S = bs.shells[1], overlap(bs)[1, 2]
    s = sum(
        begin
            p = α + β
            c * d * primitive_norm(α, 0, 0, 0) * primitive_norm(β, 0, 0, 0) * (π / p)^1.5 * Fixtures.erf_reference(sqrt(p) * 0.7)
        end for (α, c) in zip(sh.exponents, sh.coefficients), (β, d) in zip(sh.exponents, sh.coefficients)
    ) / sqrt(1 - S^2)
    # The integrand has a kink on the plane between the atoms, so the quadrature error does not fall with the level:
    # measured -5.4e-6 at level 1 and 3.8e-6 at level 3, held to ten times that.
    fine = nto(e, r, bs, mol; grid = build_grid(mol, bs, grid_level_spec(3), Float64))
    println("nto: overlap of the moduli ", s, ", level 1 error ", a.overlap - s, ", level 3 error ", fine.overlap - s)
    @test abs(a.overlap - s) <= 5.0e-5
    @test abs(fine.overlap - s) <= 5.0e-5
    @test a.distance <= 1.0e-10
    # Descending weights, the same bits in every call, and for two pairs of equal weight an orthonormal set.
    water = Fixtures.water()
    rw, bw = scf_of(RestrictedReference(), water)
    X = [0.0 0.6 0.0 0.0 0.0; 0.8 0.0 0.0 0.0 0.0]
    p, q = nto(state((X,)), rw, bw, water), nto(state((X,)), rw, bw, water)
    @test p.weights[1] ≈ [0.64, 0.36]
    @test p.holes == q.holes && p.particles == q.particles && p.overlap == q.overlap
    equal = nto(state(([1.0 0 0 0 0; 0 1.0 0 0 0] ./ sqrt(2),)), rw, bw, water)
    @test equal.weights[1] ≈ [0.5, 0.5]
    H, Sw = equal.holes[1], overlap(bw)
    @test H' * Sw * H ≈ [1 0; 0 1] atol = 1.0e-9
end

@testitem "nto: errors" setup = [Fixtures, NTORef] begin
    using QuantumEngine.SCF: RestrictedReference, UnrestrictedReference
    using QuantumEngine.Response: nto
    mol = Fixtures.h2()
    r, bs = scf_of(RestrictedReference(), mol)
    x = fill(1 / sqrt(2), 1, 1)
    @test_throws "response: a :unrestricted state of 2 spin blocks does not belong to a result of 1 spin channels" nto(state((x, x)), r, bs, mol)
    @test_throws "response: the amplitudes of block 1 are 2×2, the result has 1 virtual and 1 occupied orbitals" nto(state((zeros(2, 2),)), r, bs, mol)
    @test_throws "response: a state of 1 spin blocks cannot be :spin_flip" state((x,); spin = :spin_flip)
    @test_throws "response: a state of 2 spin blocks cannot be :singlet" state((x, x); spin = :singlet)
    @test_throws "response: the state has no amplitudes" nto(state((zeros(1, 1),)), r, bs, mol)
    # A closed shell in unrestricted form: half the weight in each block, and the triplet reference in
    # spin-flip form: the holes are α and the particles β orbitals.
    u, _ = scf_of(UnrestrictedReference(), mol)
    n = nto(state((x, -x)), u, bs, mol)
    @test n.weights[1] ≈ [0.5] && n.weights[2] ≈ [0.5]
    @test n.participation_ratio ≈ 2
    t, _ = scf_of(UnrestrictedReference(), Molecule(mol.atoms; multiplicity = 3))
    f = nto(state(([1.0 0.0; 0.0 0.0], zeros(0, 0)); spin = :spin_flip), t, bs, mol)
    @test abs.(f.holes[1][:, 1]) ≈ abs.(t.mo_coefficients[1][:, 1])
    @test abs.(f.particles[1][:, 1]) ≈ abs.(t.mo_coefficients[2][:, 1])
end

@testitem "response: options" begin
    using QuantumEngine.Response: TDOptions
    o = TDOptions()
    @test (o.nstates, o.method, o.triplets, o.tol, o.max_iter, o.solver) === (10, :tda, false, 1.0e-6, 100, :davidson)
    @test TDOptions{Float32}().tol === sqrt(eps(Float32))
    @test_throws "response: nstates must be ≥ 1, got 0" TDOptions(; nstates = 0)
    @test_throws "response: method must be :tda, :rpa or :spin_flip, got :cis" TDOptions(; method = :cis)
    @test_throws "response: tol must be finite and positive, got NaN" TDOptions(; tol = NaN)
    @test_throws "response: max_iter must be ≥ 1, got 0" TDOptions(; max_iter = 0)
    @test_throws "response: solver must be :davidson, :dense or :auto, got :qr" TDOptions(; solver = :qr)
end
