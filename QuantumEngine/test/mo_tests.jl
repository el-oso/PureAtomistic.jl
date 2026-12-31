# The density-fitted MO tensor of `Integrals` against its definition, and generic indexing.

# The naive transform and its class (b) bounds.
@testmodule MORef begin
    using QuantumEngine
    using QuantumEngine.Integrals: three_center!, ERIWorkspace
    using LinearAlgebra: qr

    export random_orthonormal, ao_three_center, naive_ri_mo

    """An `n × n` orthogonal matrix, the `Q` of a random matrix's QR factorization."""
    random_orthonormal(rng, n) = Matrix(qr(2 .* rand(rng, n, n) .- 1).Q)

    """`G3[μ, ν, A] = (μν|A)` from `three_center!`, unpacked symmetrically."""
    function ao_three_center(ctx)
        eng, aux = ctx.eng, ctx.aux
        n = eng.basis.nao
        B = zeros(n * (n + 1) ÷ 2, aux.nao)
        three_center!(B, ERIWorkspace(eng, aux), eng, aux)
        G3 = zeros(n, n, aux.nao)
        for A in 1:aux.nao
            p = 0
            for μ in 1:n, ν in 1:μ
                p += 1
                G3[μ, ν, A] = G3[ν, μ, A] = B[p, A]
            end
        end
        return G3
    end

    """
        naive_ri_mo(G3, W, C1, C2) -> (R, Rabs)

    `R[p, q, A] = Σ_C Σ_{μν} G3[μ, ν, C] C1_μp C2_νq W[C, A]`, one term at a time, and the same sum
    over the absolute value of each term.
    """
    function naive_ri_mo(G3, W, C1, C2)
        n, naux = size(G3, 1), size(G3, 3)
        n1, n2 = size(C1, 2), size(C2, 2)
        R, Rabs = zeros(n1, n2, naux), zeros(n1, n2, naux)
        for A in 1:naux, q in 1:n2, p in 1:n1
            x, xa = 0.0, 0.0
            for C in 1:naux, ν in 1:n, μ in 1:n
                t = G3[μ, ν, C] * C1[μ, p] * C2[ν, q] * W[C, A]
                x += t
                xa += abs(t)
            end
            R[p, q, A], Rabs[p, q, A] = x, xa
        end
        return R, Rabs
    end
end

# Class (b): each entry is a sum of nao² · naux products of four factors, so it is within
# `8 eps · nao² · naux · Σ|terms|` of the naive sum, for the in-core and the direct context.
@testitem "mo: ri tensor" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    n, naux = bs.nao, aux.nao
    C = random_orthonormal(MersenneTwister(32), n)
    C1, C2 = C[:, 1:5], C[:, 3:n]
    ic = RIContext(bs, aux)
    dc = RIContext(bs, aux; memory_limit_bytes = 0)
    @test ic.in_core && !dc.in_core
    R0, Rabs = naive_ri_mo(ao_three_center(ic), ic.Vinvhalf, C1, C2)
    b = 8 * eps(Float64) * n^2 * naux .* Rabs
    for ctx in (ic, dc)
        R = ri_mo_tensor(ctx, C1, C2)
        @test R isa Array{Float64, 3}
        @test size(R) == (5, n - 2, naux)
        @test all(abs.(R .- R0) .<= b)
    end
    @test maximum(abs, R0) > 0.01
    close(ic)
    close(dc)
end

# def2-universal-jkfit's metric has condition number 4.6e11 on water/6-31G, so V^{-1/2} must be
# applied accurately: Σ out² over the tensor is compared with Σ_pq r_pqᵀ V⁻¹ r_pq, the metric step
# in 512-bit BigFloat (Cholesky) on the same Float64 three-center integrals. Measured relative
# differences are at most 4.2e-12 (three random orbital sets, in-core and direct); the bound
# 1e-10 fails on an error of the 8.7e-6 the oracle's `build_ri_mo_tensors` shows on this set.
@testitem "mo: ri tensor against a BigFloat metric" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor, two_center
    using LinearAlgebra: Symmetric, cholesky
    using Random: MersenneTwister
    mol = Fixtures.water()
    bs = build_basis(mol, "6-31g")
    aux = build_basis(mol, "def2-universal-jkfit")
    n, naux = bs.nao, aux.nao
    C = random_orthonormal(MersenneTwister(32), n)
    C1, C2 = C[:, 1:5], C[:, 6:n]
    # `relative_cutoff = 0`: the metric of the reference has no eigenvalue discarded.
    ic = RIContext(bs, aux; relative_cutoff = 0.0)
    dc = RIContext(bs, aux; memory_limit_bytes = 0, relative_cutoff = 0.0)
    G3 = ao_three_center(ic)
    Q = zeros(5 * (n - 5), naux)
    for A in 1:naux
        Q[:, A] = vec(transpose(C1) * G3[:, :, A] * C2)
    end
    ref = setprecision(BigFloat, 512) do
        L = cholesky(Symmetric(big.(two_center(aux)))).L
        Float64(sum(abs2, L \ transpose(big.(Q))))
    end
    for ctx in (ic, dc)
        R = ri_mo_tensor(ctx, C1, C2)
        @test abs(sum(abs2, R) - ref) <= 1.0e-10 * ref
    end
    close(ic)
    close(dc)
end

# `view` coefficient matrices (columns of a larger matrix) give `==` results, the inputs are copied
# before any arithmetic; `OffsetArray` coefficient matrices are rejected, the outputs being indexed by
# orbital number.
@testitem "mo: generic indexing" setup = [Fixtures, MORef] begin
    using QuantumEngine.Integrals: RIContext, ri_mo_tensor
    using OffsetArrays: OffsetArray
    using Random: MersenneTwister
    mol = Fixtures.water()
    msg = "offset arrays are not supported"
    bs6 = build_basis(mol, "6-31g")
    aux = build_basis(mol, "oracle-def2-svp-jkfit"; paths = [joinpath(pkgdir(QuantumEngine), "test", "oracle", "basis")])
    n6 = bs6.nao
    C6 = random_orthonormal(MersenneTwister(34), n6)
    big6 = hcat(zeros(n6, 1), C6)
    ctx = RIContext(bs6, aux)
    @test ri_mo_tensor(ctx, view(big6, :, 2:6), view(big6, :, 4:(n6 + 1))) == ri_mo_tensor(ctx, C6[:, 1:5], C6[:, 3:n6])
    @test_throws msg ri_mo_tensor(ctx, OffsetArray(C6, 0:(n6 - 1), 1:n6), C6)
    @test_throws msg ri_mo_tensor(ctx, C6, OffsetArray(C6, 1:n6, -1:(n6 - 2)))
    @test_throws ArgumentError ri_mo_tensor(ctx, OffsetArray(C6, 0:(n6 - 1), 1:n6), C6)
    # Coefficient matrices without nao rows.
    @test_throws "integrals: C1 is 12×5, the basis has 13 functions" ri_mo_tensor(ctx, C6[1:12, 1:5], C6)
    @test_throws "integrals: C2 is 14×1, the basis has 13 functions" ri_mo_tensor(ctx, C6, zeros(14, 1))
    close(ctx)
end
