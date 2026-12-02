# The dipole, angular-momentum and electrostatic-potential matrices of `Integrals`: the dipole's
# origin shift and s-s closed form, the one-center p identity and antisymmetry of the angular
# momentum, and the ESP as the attraction of a unit point charge.

# Oracle: ⟨μ|x − o′_x|ν⟩ = ⟨μ|x − o_x|ν⟩ − (o′_x − o_x) S_μν, exact for any origins. Class (b): each
# entry sums the nprim² primitive-pair terms of a product of at most 8 rounded factors, so the
# difference is within 8 eps · (|D_k| + |o′_k − o_k| |S|) per entry.
@testitem "dipole: origin shift" setup = [Fixtures] begin
    using QuantumEngine.Integrals: dipole, overlap
    using StaticArrays: SVector
    bs = build_basis(Fixtures.water(), "6-31g")
    S = overlap(bs)
    o = SVector(0.0, 0.0, 0.0)
    o′ = SVector(0.5, -0.3, 0.2)
    D = dipole(bs)
    @test D == dipole(bs; origin = o)
    D′ = dipole(bs; origin = o′)
    for k in 1:3
        @test D[k] isa Matrix{Float64}
        @test D[k] == D[k]'
        Δ = o′[k] - o[k]
        @test all(abs.(D′[k] .- (D[k] .- Δ .* S)) .<= 8 * eps(Float64) .* (abs.(D[k]) .+ abs(Δ) .* abs.(S)))
    end
end

# Oracle: for two s primitives, ⟨a|x − o_x|b⟩ = (P_x − o_x) S_ab with P = (αA + βB)/(α + β), P in
# 256-bit BigFloat from the same Float64 inputs and S_ab the package's overlap. Tolerance: 8 eps
# relative (class (b)): the dipole shares the overlap's prefactor, and adds the E coefficient
# P_x − B_x (3 roundings), the shift B_x − o_x, their sum and the product with E^y_0 E^z_0 and the
# prefactor, and the average of the two triangles; the origin is placed so that P_x − B_x and
# B_x − o_x have the same sign on every axis, and no sum cancels.
@testitem "dipole: s-s closed form" begin
    using QuantumEngine.Basis: Shell, BasisSet
    using QuantumEngine.Integrals: dipole, overlap
    using StaticArrays: SVector
    α, β = 0.8, 1.3
    A = SVector(0.0, 0.0, 0.0)
    B = SVector(1.1 / 3, 2.2 / 3, 2.2 / 3)
    o = SVector(1.5, 2.0, 1.2)
    bs = BasisSet([Shell(A, 1, 0, [α], [1.0], 0), Shell(B, 2, 0, [β], [1.0], 1)], 2, "ss")
    Sab = overlap(bs)[1, 2]
    D = dipole(bs; origin = o)
    P = setprecision(BigFloat, 256) do
        (big(α) .* big.(A) .+ big(β) .* big.(B)) ./ (big(α) + big(β))
    end
    for k in 1:3
        ref = (P[k] - big(o[k])) * big(Sab)
        @test abs(D[k][1, 2] - ref) <= 8 * eps(Float64) * abs(ref)
    end
end

# Oracle: for normalized p functions on one center at the origin, ⟨p_x|(r × ∇)_z|p_y⟩ = 1 and
# ⟨p_y|(r × ∇)_z|p_x⟩ = −1, by integration by parts: x ∂_y p_y = p_x − 2α x y p_y and
# y ∂_x p_y = −2α x y p_y. Class (b): 4 eps per entry, the few roundings of the normalization and of
# the two products of three one-axis factors. On water/6-31G, L_k = −L_kᵀ (the operator is
# anti-Hermitian on real functions): each entry and its transpose are computed separately, each a
# sum of nprim² terms of at most 8 roundings, within 8 eps · max|L_k|.
@testitem "angular momentum: one-center p functions" setup = [Fixtures] begin
    using QuantumEngine.Basis: Shell, BasisSet, contraction_renorm
    using QuantumEngine.Integrals: angular_momentum
    using StaticArrays: SVector
    z = SVector(0.0, 0.0, 0.0)
    e = [3.0, 0.7]
    raw = [0.4, 0.7]
    for (exps, coefs) in (([0.9], [1.0]), (e, raw .* contraction_renorm(e, raw, 1)))
        bs = BasisSet([Shell(z, 1, 1, exps, coefs, 0)], 3, "p")
        Lx, Ly, Lz = angular_momentum(bs; origin = z)
        # Components x, y, z of the p shell are AOs 1, 2, 3.
        @test abs(Lz[1, 2] - 1) <= 4 * eps(Float64)
        @test abs(Lz[2, 1] + 1) <= 4 * eps(Float64)
        @test abs(Lx[2, 3] - 1) <= 4 * eps(Float64)
        @test abs(Ly[3, 1] - 1) <= 4 * eps(Float64)
    end
    bs = build_basis(Fixtures.water(), "6-31g")
    L = angular_momentum(bs; origin = SVector(0.1, -0.2, 0.3))
    for k in 1:3
        @test L[k] isa Matrix{Float64}
        @test maximum(abs, L[k]) > 0
        @test maximum(abs.(L[k] .+ L[k]')) <= 8 * eps(Float64) * maximum(abs, L[k])
    end
end

# Oracle: `esp_matrix(bs, r)` is +⟨μ|1/|r_e − r||ν⟩, and the nuclear-attraction matrix of a lone
# point charge q = 1 at r (the molecule's nuclei removed) is −⟨μ|1/|r_e − r||ν⟩. Class (b): each
# side sums the same nprim² primitive-pair terms with at most 8 roundings each, so the two are
# within 8 eps · nprim² · max|V|.
@testitem "esp: equals a unit point charge" setup = [Fixtures] begin
    using QuantumEngine.Integrals: esp_matrix, nuclear_attraction
    using StaticArrays: SVector
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    r = SVector(0.3, -0.4, 0.8)
    V = nuclear_attraction(bs, Molecule(Atom{Float64}[]; point_charges = [PointCharge(1.0, r)]))
    E = esp_matrix(bs, r)
    @test E isa Matrix{Float64}
    @test E == E'
    nprim = maximum(length(s.exponents) for s in bs.shells)
    @test maximum(abs.(E .+ V)) <= 8 * eps(Float64) * nprim^2 * maximum(abs, V)
end
